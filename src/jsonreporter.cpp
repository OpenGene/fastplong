#include "jsonreporter.h"

JsonReporter::JsonReporter(Options* opt){
    mOptions = opt;
}

JsonReporter::~JsonReporter(){
}

static void writeCommand(ostream& ofs, const string& value) {
    static const char hex[] = "0123456789abcdef";
    ofs << "\t\"command\": \"";
    for(unsigned char c : value) {
        if(c == '"' || c == '\\')
            ofs << '\\' << c;
        else if(c < 0x20)
            ofs << "\\u00" << hex[c >> 4] << hex[c & 0xf];
        else
            ofs << c;
    }
    ofs << "\"" << endl;
}

extern string command;
void JsonReporter::report(FilterResult* result, Stats* preStats1, Stats* postStats1) {
    ofstream ofs;
    ofs.open(mOptions->jsonFile, ifstream::out);
    ofs << "{" << endl;

    if(!preStats1 || !postStats1) {
        ofs << "\t" << "\"summary\": {" << endl;
        ofs << "\t\t" << "\"fastplong_version\": \""<< FASTPLONG_VER << "\"";
        if(mOptions->ontSummary.enabled()) {
            ofs << "," << endl;
            ofs << "\t\t" << "\"ont_sequencing_summary\": ";
            mOptions->ontSummary.reportJson(ofs, "\t\t");
            ofs << endl;
        } else {
            ofs << endl;
        }
        ofs << "\t" << "}," << endl;
        writeCommand(ofs, command);
        ofs << "}";
        return;
    }

    long pre_total_reads = preStats1->getReads();

    long pre_total_bases = preStats1->getBases();

    long pre_q20_bases = preStats1->getQ20();

    long pre_q30_bases = preStats1->getQ30();

    long pre_total_gc = preStats1->getGCNumber();

    long post_total_reads = postStats1->getReads();

    long post_total_bases = postStats1->getBases();

    long post_q20_bases = postStats1->getQ20();

    long post_q30_bases = postStats1->getQ30();

    long post_total_gc = postStats1->getGCNumber();

    // summary
    ofs << "\t" << "\"summary\": {" << endl;
    ofs << "\t\t" << "\"fastplong_version\": \""<< FASTPLONG_VER << "\"," << endl;
    ofs << "\t\t" << "\"before_filtering\": {" << endl;
    ofs << "\t\t\t" << "\"total_reads\":" << pre_total_reads << "," << endl; 
    ofs << "\t\t\t" << "\"total_bases\":" << pre_total_bases << "," << endl; 
    ofs << "\t\t\t" << "\"q20_bases\":" << pre_q20_bases << "," << endl; 
    ofs << "\t\t\t" << "\"q30_bases\":" << pre_q30_bases << "," << endl; 
    ofs << "\t\t\t" << "\"q20_rate\":" << (pre_total_bases == 0?0.0:(double)pre_q20_bases / (double)pre_total_bases) << "," << endl; 
    ofs << "\t\t\t" << "\"q30_rate\":" << (pre_total_bases == 0?0.0:(double)pre_q30_bases / (double)pre_total_bases) << "," << endl; 
    ofs << "\t\t\t" << "\"read_mean_length\":" << preStats1->getMeanLength() << "," << endl;
    ofs << "\t\t\t" << "\"gc_content\":" << (pre_total_bases == 0?0.0:(double)pre_total_gc / (double)pre_total_bases)  << endl; 
    ofs << "\t\t" << "}," << endl;

    ofs << "\t\t" << "\"after_filtering\": {" << endl;
    ofs << "\t\t\t" << "\"total_reads\":" << post_total_reads << "," << endl; 
    ofs << "\t\t\t" << "\"total_bases\":" << post_total_bases << "," << endl; 
    ofs << "\t\t\t" << "\"q20_bases\":" << post_q20_bases << "," << endl; 
    ofs << "\t\t\t" << "\"q30_bases\":" << post_q30_bases << "," << endl; 
    ofs << "\t\t\t" << "\"q20_rate\":" << (post_total_bases == 0?0.0:(double)post_q20_bases / (double)post_total_bases) << "," << endl; 
    ofs << "\t\t\t" << "\"q30_rate\":" << (post_total_bases == 0?0.0:(double)post_q30_bases / (double)post_total_bases) << "," << endl; 
    ofs << "\t\t\t" << "\"read_mean_length\":" << postStats1->getMeanLength() << "," << endl;
    ofs << "\t\t\t" << "\"gc_content\":" << (post_total_bases == 0?0.0:(double)post_total_gc / (double)post_total_bases)  << endl; 
    ofs << "\t\t" << "}";
    if(mOptions->sampling.enabled) {
        long clean_reads_before_sampling = post_total_reads + (result ? result->getSamplingDroppedReads() : 0);
        long clean_bases_before_sampling = post_total_bases + (result ? result->getSamplingDroppedBases() : 0);
        ofs << "," << endl;
        ofs << "\t\t" << "\"sampling\": {" << endl;
        ofs << "\t\t\t" << "\"target_bases\":" << (mOptions->sampling.targetBasesSpecified ? mOptions->sampling.targetBases : 0) << "," << endl;
        ofs << "\t\t\t" << "\"sample_rate\":" << mOptions->sampling.sampleRate << "," << endl;
        ofs << "\t\t\t" << "\"seed\":" << mOptions->sampling.seed << "," << endl;
        ofs << "\t\t\t" << "\"clean_reads_before_sampling\":" << clean_reads_before_sampling << "," << endl;
        ofs << "\t\t\t" << "\"clean_bases_before_sampling\":" << clean_bases_before_sampling << endl;
        ofs << "\t\t" << "}";
    } else if(mOptions->bestRead.enabled) {
        ofs << "," << endl;
        ofs << "\t\t" << "\"best_read_selection\": {" << endl;
        ofs << "\t\t\t" << "\"mode\":\"" << (mOptions->bestRead.bestReadsSpecified ? "best_reads" : "best_bases") << "\"," << endl;
        ofs << "\t\t\t" << "\"best_reads\":" << (mOptions->bestRead.bestReadsSpecified ? mOptions->bestRead.bestReads : 0) << "," << endl;
        ofs << "\t\t\t" << "\"best_bases\":" << (mOptions->bestRead.bestBasesSpecified ? mOptions->bestRead.bestBases : 0) << "," << endl;
        ofs << "\t\t\t" << "\"candidate_reads\":" << mOptions->bestRead.candidateReads << "," << endl;
        ofs << "\t\t\t" << "\"candidate_bases\":" << mOptions->bestRead.candidateBases << "," << endl;
        ofs << "\t\t\t" << "\"selected_reads\":" << mOptions->bestRead.selectedReads << "," << endl;
        ofs << "\t\t\t" << "\"selected_bases\":" << mOptions->bestRead.selectedBases << endl;
        ofs << "\t\t" << "}";
    }
    if(mOptions->bestReadSegment.enabled) {
        ofs << "," << endl;
        ofs << "\t\t" << "\"best_read_segment\": {" << endl;
        ofs << "\t\t\t" << "\"window_size\":" << mOptions->bestReadSegment.windowSize << "," << endl;
        ofs << "\t\t\t" << "\"mean_quality\":" << mOptions->bestReadSegment.quality << endl;
        ofs << "\t\t" << "}";
    }

    ofs << endl;

    ofs << "\t" << "}," << endl;

    if(result) {
        ofs << "\t" << "\"filtering_result\": " ;
        result -> reportJson(ofs, "\t");
    }

    if(result && mOptions->adapterCuttingEnabled()) {
        ofs << "\t" << "\"adapter_cutting\": " ;
        result -> reportAdapterJson(ofs, "\t");
    }

    if(result && mOptions->polyXTrimmingEnabled()) {
        ofs << "\t" << "\"polyx_trimming\": " ;
        result -> reportPolyXTrimJson(ofs, "\t");
    }

    if(preStats1) {
        ofs << "\t" << "\"read_before_filtering\": " ;
        preStats1 -> reportJson(ofs, "\t");
    }

    if(postStats1) {
        string name = "read_after_filtering";
        ofs << "\t" << "\"" << name << "\": " ;
        postStats1 -> reportJson(ofs, "\t");
    }

    if(mOptions->ontSummary.enabled()) {
        ofs << "\t" << "\"ont_sequencing_summary\": ";
        mOptions->ontSummary.reportJson(ofs, "\t");
        ofs << "," << endl;
    }

    writeCommand(ofs, command);

    ofs << "}";
}
