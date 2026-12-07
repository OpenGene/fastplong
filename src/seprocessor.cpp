#include "seprocessor.h"
#include "fastqreader.h"
#include <iostream>
#include <unistd.h>
#include <functional>
#include <thread>
#include <memory.h>
#include <stdint.h>
#include <algorithm>
#include "util.h"
#include "jsonreporter.h"
#include "htmlreporter.h"
#include "adaptertrimmer.h"
#include "polyx.h"
#include "libdeflate.h"

SingleEndProcessor::SingleEndProcessor(Options* opt){
    mOptions = opt;
    mReaderFinished = false;
    mFinishedThreads = 0;
    mFilter = new Filter(opt);
    mLeftWriter =  NULL;
    mFailedWriter = NULL;

    mPackReadCounter = 0;
    mPackProcessedCounter = 0;

    mReadPool = new ReadPool(mOptions);
}

SingleEndProcessor::~SingleEndProcessor() {
    delete mFilter;
    if(mReadPool) {
        delete mReadPool;
        mReadPool = NULL;
    }
    delete[] mInputLists;
}

void SingleEndProcessor::initOutput() {
    if(mOptions->sampling.evaluating || mOptions->bestRead.evaluating)
        return;
    if(!mOptions->failedOut.empty())
        mFailedWriter = new WriterThread(mOptions, mOptions->failedOut);
    if(mOptions->out.empty() && !mOptions->outputToSTDOUT)
        return;
    mLeftWriter = new WriterThread(mOptions, mOptions->out, mOptions->outputToSTDOUT);
}

void SingleEndProcessor::closeOutput() {
    if(mLeftWriter) {
        delete mLeftWriter;
        mLeftWriter = NULL;
    }
    if(mFailedWriter) {
        delete mFailedWriter;
        mFailedWriter = NULL;
    }
}

void SingleEndProcessor::initConfig(ThreadConfig* config) {
    if(mOptions->out.empty())
        return;

    if(mOptions->split.enabled) {
        config->initWriterForSplit();
    }
}

bool SingleEndProcessor::process(ProcessingResult* result){
    if(!mOptions->split.enabled)
        initOutput();

    mInputLists = new SingleProducerSingleConsumerList<ReadPack*>*[mOptions->thread];

    ThreadConfig** configs = new ThreadConfig*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        mInputLists[t] = new SingleProducerSingleConsumerList<ReadPack*>();
        configs[t] = new ThreadConfig(mOptions, t, false);
        configs[t]->setInputList(mInputLists[t]);
        initConfig(configs[t]);
    }

    std::thread readerThread(std::bind(&SingleEndProcessor::readerTask, this));

    std::thread** threads = new thread*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        threads[t] = new std::thread(std::bind(&SingleEndProcessor::processorTask, this, configs[t]));
    }

    std::thread* leftWriterThread = NULL;
    std::thread* failedWriterThread = NULL;
    if(mLeftWriter)
        leftWriterThread = new std::thread(std::bind(&SingleEndProcessor::writerTask, this, mLeftWriter));
    if(mFailedWriter)
        failedWriterThread = new std::thread(std::bind(&SingleEndProcessor::writerTask, this, mFailedWriter));

    readerThread.join();
    for(int t=0; t<mOptions->thread; t++){
        threads[t]->join();
    }

    if(!mOptions->split.enabled) {
        if(leftWriterThread)
            leftWriterThread->join();
        if(failedWriterThread)
            failedWriterThread->join();
    }

    if(mOptions->verbose)
        loginfo("start to generate reports\n");

    // merge stats and read filter results
    vector<Stats*> preStats;
    vector<Stats*> postStats;
    vector<FilterResult*> filterResults;
    for(int t=0; t<mOptions->thread; t++){
        preStats.push_back(configs[t]->getPreStats1());
        postStats.push_back(configs[t]->getPostStats1());
        filterResults.push_back(configs[t]->getFilterResult());
    }
    Stats* finalPreStats = Stats::merge(preStats);
    finalPreStats->calcLengthHistogram();
    Stats* finalPostStats = Stats::merge(postStats);
    finalPostStats->calcLengthHistogram();
    FilterResult* finalFilterResult = FilterResult::merge(filterResults);

    if(result) {
        result->beforeFilteringReads = finalPreStats->getReads();
        result->beforeFilteringBases = finalPreStats->getBases();
        result->afterFilteringReads = finalPostStats->getReads();
        result->afterFilteringBases = finalPostStats->getBases();
        result->bestReadCandidates = finalFilterResult->getBestReadCandidates();
    }

    // read filter results to the first thread's
    for(int t=1; t<mOptions->thread; t++){
        preStats.push_back(configs[t]->getPreStats1());
        postStats.push_back(configs[t]->getPostStats1());
    }

    if(!mOptions->sampling.evaluating && !mOptions->bestRead.evaluating) {
        cerr << "Before filtering:"<<endl;
        finalPreStats->print();
        cerr << endl;
        cerr << "After filtering:"<<endl;
        finalPostStats->print();

        cerr << endl;
        cerr << "Filtering result:"<<endl;
        finalFilterResult->print();


        // make JSON report
        JsonReporter jr(mOptions);
        jr.report(finalFilterResult, finalPreStats, finalPostStats);

        // make HTML report
        HtmlReporter hr(mOptions);
        hr.report(finalFilterResult, finalPreStats, finalPostStats);
    }

    // clean up
    for(int t=0; t<mOptions->thread; t++){
        delete threads[t];
        threads[t] = NULL;
        delete configs[t];
        configs[t] = NULL;
    }

    delete finalPreStats;
    delete finalPostStats;
    delete finalFilterResult;

    delete[] threads;
    delete[] configs;

    if(leftWriterThread)
        delete leftWriterThread;
    if(failedWriterThread)
        delete failedWriterThread;

    if(!mOptions->split.enabled)
        closeOutput();

    return true;
}

void SingleEndProcessor::recycleToPool(int tid, Read* r) {
    // failed to recycle, then delete it
    if(!mReadPool->input(tid, r))
        delete r;
}

static unsigned long long makeReadSelectionKey(Read* r) {
    uint64_t h = 1469598103934665603ULL;
    const uint64_t prime = 1099511628211ULL;
    const string* name = r->mName;
    const string* seq = r->mSeq;
    for(size_t i=0; i<name->size(); i++) {
        h ^= (unsigned char)(*name)[i];
        h *= prime;
    }
    h ^= 0xff;
    h *= prime;
    for(size_t i=0; i<seq->size(); i++) {
        h ^= (unsigned char)(*seq)[i];
        h *= prime;
    }
    return h;
}

static unsigned long long makeTopReadSelectionKey(long readIndex, int fragmentIndex) {
    uint64_t h = 1469598103934665603ULL;
    const uint64_t prime = 1099511628211ULL;
    h ^= (uint64_t)readIndex;
    h *= prime;
    h ^= 0xff;
    h *= prime;
    h ^= (uint64_t)fragmentIndex;
    h *= prime;
    return h;
}

static double meanReadQuality(Read* r) {
    const string* qual = r->mQuality;
    if(qual->empty())
        return 0.0;
    long total = 0;
    for(size_t i=0; i<qual->size(); i++)
        total += (*qual)[i] - 33;
    return (double)total / (double)qual->size();
}

static void addChimeraAdapter(vector<string>& adapters, const string& adapter) {
    if(adapter.empty() || adapter == "auto")
        return;
    if(find(adapters.begin(), adapters.end(), adapter) == adapters.end())
        adapters.push_back(adapter);
}

static vector<string> getChimeraAdapters(Options* options) {
    vector<string> adapters;
    addChimeraAdapter(adapters, options->adapter.sequenceStart);
    addChimeraAdapter(adapters, options->adapter.sequenceEnd);
    for(size_t i=0; i<options->adapter.seqsInFasta.size(); i++)
        addChimeraAdapter(adapters, options->adapter.seqsInFasta[i]);
    return adapters;
}

bool SingleEndProcessor::shallKeepBySampling(Read* r) {
    if(!mOptions->sampling.enabled || mOptions->sampling.evaluating)
        return true;
    if(mOptions->sampling.sampleRate >= 1.0)
        return true;
    if(mOptions->sampling.sampleRate <= 0.0)
        return false;

    uint64_t h = 1469598103934665603ULL ^ (uint64_t)mOptions->sampling.seed;
    const uint64_t prime = 1099511628211ULL;
    h ^= makeReadSelectionKey(r);
    h *= prime;

    double fraction = (h >> 11) * (1.0 / 9007199254740992.0);
    return fraction < mOptions->sampling.sampleRate;
}

bool SingleEndProcessor::shallKeepByTopReadSelection(unsigned long long key) {
    if(!mOptions->bestRead.enabled || mOptions->bestRead.evaluating)
        return true;
    return mOptions->bestRead.retainedKeys.count(key) > 0;
}

template<bool samplingEnabled, bool bestReadEnabled>
bool SingleEndProcessor::processSingleEnd(ReadPack* pack, ThreadConfig* config){
    string* outstr = new string();
    string* failedOut = new string();
    int tid = config->getThreadId();
    vector<string> chimeraAdapters;
    bool chimeraDetectionEnabled = false;
    if(mOptions->adapter.enabled && mOptions->adapter.splitChimera) {
        chimeraAdapters = getChimeraAdapters(mOptions);
        chimeraDetectionEnabled = !chimeraAdapters.empty();
    }

    int readPassed = 0;
    for(int p=0;p<pack->count;p++){

        // original read1
        Read* or1 = pack->data[p];

        // stats the original read before trimming
        config->getPreStats1()->statRead(or1);

        int frontTrimmed = 0;
        // trim in head and tail, and apply quality cut in sliding window
        Read* r1 = mFilter->trimAndCut(or1, mOptions->trim.front, mOptions->trim.tail, frontTrimmed);

        if(r1 != NULL) {
            if(mOptions->polyXTrim.enabled)
                PolyX::trimPolyX(r1, config->getFilterResult(), mOptions->polyXTrim.minLen);
        }

        vector<Read*> outReads;
        int forcedFilterResult = PASS_FILTER;

        if(r1 != NULL && mOptions->adapter.enabled){
            int trimmed = 0;
            if(!mOptions->adapter.sequenceStart.empty())
                trimmed += AdapterTrimmer::trimBySequenceStart(r1, config->getFilterResult(), mOptions->adapter.sequenceStart, mOptions->adapter.edMax, mOptions->adapter.trimmingExtension);
            if(!mOptions->adapter.sequenceEnd.empty())
                trimmed += AdapterTrimmer::trimBySequenceEnd(r1, config->getFilterResult(), mOptions->adapter.sequenceEnd,mOptions->adapter.edMax, mOptions->adapter.trimmingExtension);
            if(mOptions->adapter.hasFasta) {
                trimmed += AdapterTrimmer::trimByMultiSequences(r1, config->getFilterResult(), mOptions->adapter.seqsInFasta, mOptions->adapter.edMax,mOptions->adapter.trimmingExtension);
            }
            if(trimmed > 0) {
                config->getFilterResult()->addReadTrimmed(trimmed);
            }

            if(chimeraDetectionEnabled) {
                if(mOptions->adapter.discardChimera) {
                    int start = -1;
                    int len = 0;
                    bool foundMiddleAdapter = AdapterTrimmer::findNextMiddleAdapter(r1, chimeraAdapters, 0, start, len, mOptions->adapter.edMax);
                    if(foundMiddleAdapter) {
                        int regionStart = max(0, start - mOptions->adapter.trimmingExtension);
                        int regionEnd = min(r1->length() - 1, start + len + mOptions->adapter.trimmingExtension - 1);
                        config->getFilterResult()->addChimericRead(regionEnd - regionStart + 1, 0);
                        forcedFilterResult = FAIL_CHIMERA;
                    }
                    outReads.push_back(r1);
                } else {
                    outReads = AdapterTrimmer::splitByMiddleAdapters(r1, config->getFilterResult(), chimeraAdapters, mOptions->adapter.edMax, mOptions->adapter.trimmingExtension, mOptions->adapter.chimeraMinSegmentLength);
                    if(outReads.empty()) {
                        forcedFilterResult = FAIL_CHIMERA;
                        outReads.push_back(r1);
                    }
                }
            } else {
                outReads.push_back(r1);
            }
        } else if(r1 != NULL) {
            outReads.push_back(r1);
        }

        // keep only the best high-quality segment for each processed read
        if(forcedFilterResult == PASS_FILTER && mOptions->bestReadSegment.enabled && outReads.size() > 0) {
            vector<Read*> tmpReads;
            for(int i=0; i<outReads.size(); i++) {
                Read* rr = outReads[i];
                int trimmedBases = 0;
                Read* bestSegment = mFilter->keepBestReadSegment(rr, mOptions->bestReadSegment.windowSize, mOptions->bestReadSegment.quality, trimmedBases);
                if(trimmedBases > 0)
                    config->getFilterResult()->addBestReadSegmentTrimmed(trimmedBases);
                if(bestSegment != NULL)
                    tmpReads.push_back(bestSegment);
                if(bestSegment != rr && rr != or1 && rr != r1 && rr != NULL)
                    recycleToPool(tid, rr);
            }
            outReads = tmpReads;
        }

        //break by low quality regions
        if(forcedFilterResult == PASS_FILTER && mOptions->breakOpt.enabled && outReads.size() > 0) {
            vector<Read*> tmpReads;
            for(int i=0; i<outReads.size(); i++) {
                Read* rr = outReads[i];
                vector<pair<int, int>> regions = mFilter->detectLowQualityRegions(rr, mOptions->breakOpt.windowSize, mOptions->breakOpt.quality);
                if(regions.size() > 0) {
                    vector<Read*> brs = rr->breakByRegions(regions);
                    for(int j=0; j<brs.size(); j++)
                        tmpReads.push_back(brs[j]);
                    // release the read if it's created by breaking gap
                    if(rr != or1 && rr != r1)
                        recycleToPool(tid, rr);
                } else {
                    tmpReads.push_back(rr);
                }
            }
            outReads = tmpReads;
        }
        // mask by low quality regions
        if(forcedFilterResult == PASS_FILTER && mOptions->mask.enabled && outReads.size() > 0) {
            for(int i=0; i<outReads.size(); i++) {
                Read* rr = outReads[i];
                vector<pair<int, int>> regions = mFilter->detectLowQualityRegions(rr, mOptions->mask.windowSize, mOptions->mask.quality);
                for(int j=0; j<regions.size(); j++) {
                    rr->maskRegionWithN(regions[j].first, regions[j].second - regions[j].first + 1);
                }
            }
        }

        bool passed = false;
        if(!samplingEnabled && !bestReadEnabled) {
            for(int i=0; i<outReads.size(); i++) {

                Read* outr = outReads[i];
                int result = forcedFilterResult == PASS_FILTER ? mFilter->passFilter(outr) : forcedFilterResult;

                config->addFilterResult(result, 1);

                if( outr != NULL &&  result == PASS_FILTER) {
                    outr->appendToString(outstr);

                    passed = true;
                    // stats the read after filtering
                    config->getPostStats1()->statRead(outr);
                } else if(mFailedWriter && outReads.size() == 1) {
                    or1->appendToStringWithTag(failedOut, FAILED_TYPES[result]);
                }

                // release the read if it's created by breaking gap
                if(outr != or1 && outr!= r1 && outr != NULL)
                    recycleToPool(tid, outr);
            }
        } else if(bestReadEnabled) {
            for(int i=0; i<outReads.size(); i++) {

                Read* outr = outReads[i];
                int result = forcedFilterResult == PASS_FILTER ? mFilter->passFilter(outr) : forcedFilterResult;

                if( outr != NULL &&  result == PASS_FILTER) {
                    unsigned long long key = makeTopReadSelectionKey(pack->start + p, i);
                    if(mOptions->bestRead.evaluating) {
                        config->addFilterResult(result, 1);
                        config->getFilterResult()->addBestReadCandidate(key, meanReadQuality(outr), outr->length());

                        passed = true;
                        // stats all clean reads during best read evaluation
                        config->getPostStats1()->statRead(outr);
                    } else if(shallKeepByTopReadSelection(key)) {
                        config->addFilterResult(result, 1);
                        outr->appendToString(outstr);

                        passed = true;
                        // stats selected clean reads
                        config->getPostStats1()->statRead(outr);
                    }
                } else if(mFailedWriter && outReads.size() == 1) {
                    config->addFilterResult(result, 1);
                    or1->appendToStringWithTag(failedOut, FAILED_TYPES[result]);
                } else {
                    config->addFilterResult(result, 1);
                }

                // release the read if it's created by breaking gap
                if(outr != or1 && outr!= r1 && outr != NULL)
                    recycleToPool(tid, outr);
            }
        } else {
            for(int i=0; i<outReads.size(); i++) {

                Read* outr = outReads[i];
                int result = forcedFilterResult == PASS_FILTER ? mFilter->passFilter(outr) : forcedFilterResult;

                if( outr != NULL &&  result == PASS_FILTER) {
                    if(shallKeepBySampling(outr)) {
                        config->addFilterResult(result, 1);
                        outr->appendToString(outstr);

                        passed = true;
                        // stats the read after filtering and sampling
                        config->getPostStats1()->statRead(outr);
                    } else {
                        config->getFilterResult()->addSamplingDropped(outr->length());
                    }
                } else if(mFailedWriter && outReads.size() == 1) {
                    config->addFilterResult(result, 1);
                    or1->appendToStringWithTag(failedOut, FAILED_TYPES[result]);
                } else {
                    config->addFilterResult(result, 1);
                }

                // release the read if it's created by breaking gap
                if(outr != or1 && outr!= r1 && outr != NULL)
                    recycleToPool(tid, outr);
            }
        }

        if(passed)
            readPassed++;

        // if no trimming applied, r1 should be identical to or1
        if(r1 != or1 && r1 != NULL)
            recycleToPool(tid, r1);

        recycleToPool(tid, or1);
    }

    if(mOptions->split.enabled) {
        // split output by each worker thread
        if(!mOptions->out.empty())
            config->getWriter1()->writeString(outstr);
    } 

    if(mLeftWriter) {
        bool outCompressed = false;
        if(mLeftWriter->isZipped() && outstr->size() >= 65536 &&
           mLeftWriter->shouldCompressInWorker(tid)) {
            libdeflate_compressor* comp = config->getCompressor();
            if(comp != NULL) {
                const size_t bound = libdeflate_gzip_compress_bound(comp, outstr->size());
                string& scratch = config->getCompressScratch();
                if(scratch.size() < bound) {
                    scratch.resize(bound);
                }
                const size_t outsize = libdeflate_gzip_compress(
                    comp, outstr->data(), outstr->size(), &scratch[0], bound);
                if(outsize > 0) {
                    string* gz = new string(scratch.data(), outsize);
                    delete outstr;
                    outstr = gz;
                    outCompressed = true;
                }
                if(scratch.capacity() > static_cast<size_t>(mOptions->writerBufferSize)) {
                    string().swap(scratch);
                }
            }
        }
        mLeftWriter->input(tid, outstr, outCompressed);
        outstr = NULL;
    }
    if(mFailedWriter) {
        // write failed data
        mFailedWriter->input(tid, failedOut);
        failedOut = NULL;
    }

    if(mOptions->split.byFileLines)
        config->markProcessed(readPassed);
    else
        config->markProcessed(pack->count);

    if(outstr)
        delete outstr;
    if(failedOut)
        delete failedOut;

    delete pack->data;
    delete pack;

    mPackProcessedCounter++;

    return true;
}

void SingleEndProcessor::readerTask()
{
    if(mOptions->verbose)
        loginfo("start to load data");
    long lastReported = 0;
    int slept = 0;
    long readNum = 0;
    bool splitSizeReEvaluated = false;
    Read** data = new Read*[PACK_SIZE];
    memset(data, 0, sizeof(Read*)*PACK_SIZE);
    FastqReader reader(mOptions->in, true);
    reader.setReadPool(mReadPool);
    int count=0;
    bool needToBreak = false;
    while(true){
        Read* read = reader.read();
        if(!read || needToBreak){
            // the last pack
            ReadPack* pack = new ReadPack;
            pack->data = data;
            pack->count = count;
            pack->start = readNum;
            mInputLists[mPackReadCounter % mOptions->thread]->produce(pack);
            mPackReadCounter++;
            data = NULL;
            if(read) {
                delete read;
                read = NULL;
            }
            break;
        }
        data[count] = read;
        count++;
        // configured to process only first N reads
        if(mOptions->readsToProcess >0 && count + readNum >= mOptions->readsToProcess) {
            needToBreak = true;
        }
        if(mOptions->verbose && count + readNum >= lastReported + 1000000) {
            lastReported = count + readNum;
            string msg = "loaded " + to_string((lastReported/1000000)) + "M reads";
            loginfo(msg);
        }
        // a full pack
        if(count == PACK_SIZE || needToBreak){
            ReadPack* pack = new ReadPack;
            pack->data = data;
            pack->count = count;
            pack->start = readNum;
            mInputLists[mPackReadCounter % mOptions->thread]->produce(pack);
            mPackReadCounter++;
            //re-initialize data for next pack
            data = new Read*[PACK_SIZE];
            memset(data, 0, sizeof(Read*)*PACK_SIZE);
            // if the processor is far behind this reader, sleep and wait to limit memory usage
            while( mPackReadCounter - mPackProcessedCounter > PACK_IN_MEM_LIMIT){
                //cerr<<"sleep"<<endl;
                slept++;
                usleep(100);
            }
            readNum += count;
            // if the writer threads are far behind this reader, sleep and wait
            // check this only when necessary
            if(readNum % (PACK_SIZE * PACK_IN_MEM_LIMIT) == 0 && mLeftWriter) {
                while(mLeftWriter->bufferLength() > PACK_IN_MEM_LIMIT) {
                    slept++;
                    usleep(1000);
                }
            }
            // reset count to 0
            count = 0;
            // re-evaluate split size
            // TODO: following codes are commented since it may cause threading related conflicts in some systems
            /*if(mOptions->split.needEvaluation && !splitSizeReEvaluated && readNum >= mOptions->split.size) {
                splitSizeReEvaluated = true;
                // greater than the initial evaluation
                if(readNum >= 1024*1024) {
                    size_t bytesRead;
                    size_t bytesTotal;
                    reader.getBytes(bytesRead, bytesTotal);
                    mOptions->split.size *=  (double)bytesTotal / ((double)bytesRead * (double) mOptions->split.number);
                    if(mOptions->split.size <= 0)
                        mOptions->split.size = 1;
                }
            }*/
        }
    }

    for(int t=0; t<mOptions->thread; t++)
        mInputLists[t]->setProducerFinished();

    //std::unique_lock<std::mutex> lock(mRepo.readCounterMtx);
    mReaderFinished = true;
    if(mOptions->verbose) {
        loginfo("Loading completed with " + to_string(mPackReadCounter) + " packs");
    }
    //lock.unlock();

    // if the last data initialized is not used, free it
    if(data != NULL)
        delete[] data;
}

void SingleEndProcessor::processorTask(ThreadConfig* config)
{
    if(mOptions->bestRead.enabled)
        processorTaskImpl<false, true>(config);
    else if(mOptions->sampling.enabled)
        processorTaskImpl<true, false>(config);
    else
        processorTaskImpl<false, false>(config);
}

template<bool samplingEnabled, bool bestReadEnabled>
void SingleEndProcessor::processorTaskImpl(ThreadConfig* config)
{
    SingleProducerSingleConsumerList<ReadPack*>* input = config->getInput();
    while(true) {
        if(config->canBeStopped()){
            break;
        }
        while(input->canBeConsumed()) {
            ReadPack* data = input->consume();
            processSingleEnd<samplingEnabled, bestReadEnabled>(data, config);
        }
        if(input->isProducerFinished()) {
            if(!input->canBeConsumed()) {
                if(mOptions->verbose) {
                    string msg = "thread " + to_string(config->getThreadId() + 1) + " data processing completed";
                    loginfo(msg);
                }
                break;
            }
        } else {
            usleep(100);
        }
    }
    input->setConsumerFinished();        

    mFinishedThreads++;
    if(mFinishedThreads == mOptions->thread) {
        if(mLeftWriter)
            mLeftWriter->setInputCompleted();
        if(mFailedWriter)
            mFailedWriter->setInputCompleted();
    }

    if(mOptions->verbose) {
        string msg = "thread " + to_string(config->getThreadId() + 1) + " finished";
        loginfo(msg);
    }
}

void SingleEndProcessor::writerTask(WriterThread* config)
{
    while(true) {
        if(config->isCompleted()){
            // last check for possible threading related issue
            config->output();
            break;
        }
        config->output();
    }

    if(mOptions->verbose) {
        string msg = config->getFilename() + " writer finished";
        loginfo(msg);
    }
}
