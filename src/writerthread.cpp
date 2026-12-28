#include "writerthread.h"
#include "util.h"
#include <memory.h>
#include <type_traits>
#include <unistd.h>

static_assert(std::is_trivially_copyable<WriteChunk>::value,
              "WriteChunk must be trivially copyable for SPSCList memset");

WriterThread::WriterThread(Options* opt, string filename, bool isSTDOUT){
    mOptions = opt;

    mWriter1 = NULL;

    mInputCompleted = false;
    mFilename = filename;

    initWriter(filename, isSTDOUT);
    initBufferLists();
    mWorkingBufferList = 0; // 0 ~ mOptions->thread-1
    mBufferLength = 0;
    mUncompressedBytes = 0;
    mWorkerCompress = false;
    mLowWaterBytes = mOptions->writerBufferSize > 0
                         ? static_cast<long>(mOptions->writerBufferSize)
                         : 1L;
    mHighWaterBytes = mLowWaterBytes * 2;
}

WriterThread::~WriterThread() {
    cleanup();
}

bool WriterThread::isCompleted() 
{
    return mInputCompleted && (mBufferLength==0);
}

bool WriterThread::setInputCompleted() {
    mInputCompleted = true;
    for(int t=0; t<mOptions->thread; t++) {
        mBufferLists[t]->setProducerFinished();
    }
    return true;
}

void WriterThread::output(){
    SingleProducerSingleConsumerList<WriteChunk>* list = mBufferLists[mWorkingBufferList];
    if(!list->canBeConsumed()) {
        mWorkerCompress.store(false, std::memory_order_relaxed);
        usleep(100);
    } else {
        WriteChunk chunk = list->consume();
        const long sz = chunk.compressed ? 0L : static_cast<long>(chunk.data->size());
        if(chunk.compressed) {
            mWriter1->writeRaw(chunk.data->data(), chunk.data->size());
        } else {
            mWriter1->write(chunk.data->data(), chunk.data->size());
        }
        delete chunk.data;
        mBufferLength--;
        mPerThreadPending[mWorkingBufferList].fetch_sub(1, std::memory_order_relaxed);
        if(sz > 0) {
            const long bytes = mUncompressedBytes.fetch_sub(sz, std::memory_order_relaxed) - sz;
            if(bytes <= mLowWaterBytes) {
                mWorkerCompress.store(false, std::memory_order_relaxed);
            }
        }
        mWorkingBufferList = (mWorkingBufferList+1)%mOptions->thread;
    }
}


void WriterThread::input(int tid, string* data, bool compressed) {
    mPerThreadPending[tid].fetch_add(1, std::memory_order_relaxed);
    const long sz = compressed ? 0L : static_cast<long>(data->size());
    if(sz > 0) {
        const long bytes = mUncompressedBytes.fetch_add(sz, std::memory_order_relaxed) + sz;
        if(bytes >= mHighWaterBytes) {
            bool allQueued = true;
            for(int t = 0; t < mOptions->thread; t++) {
                if(mPerThreadPending[t].load(std::memory_order_relaxed) < 2) {
                    allQueued = false;
                    break;
                }
            }
            if(allQueued) {
                mWorkerCompress.store(true, std::memory_order_relaxed);
            }
        }
    }
    WriteChunk chunk;
    chunk.data = data;
    chunk.compressed = compressed;
    mBufferLists[tid]->produce(chunk);
    mBufferLength++;
}

void WriterThread::cleanup() {
    deleteWriter();
    for(int t=0; t<mOptions->thread; t++) {
        delete mBufferLists[t];
    }
    delete[] mBufferLists;
    mBufferLists = NULL;
    delete[] mPerThreadPending;
    mPerThreadPending = NULL;
}

void WriterThread::deleteWriter() {
    if(mWriter1 != NULL) {
        delete mWriter1;
        mWriter1 = NULL;
    }
}

void WriterThread::initWriter(string filename1, bool isSTDOUT) {
    deleteWriter();
    mWriter1 = new Writer(mOptions, filename1, mOptions->compression, isSTDOUT);
}

void WriterThread::initBufferLists() {
    mBufferLists = new SingleProducerSingleConsumerList<WriteChunk>*[mOptions->thread];
    mPerThreadPending = new atomic_long[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++) {
        mBufferLists[t] = new SingleProducerSingleConsumerList<WriteChunk>();
        mPerThreadPending[t].store(0, std::memory_order_relaxed);
    }
}
