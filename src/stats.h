#ifndef STATS_H
#define STATS_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <utility>
#include <vector>
#include <map>
#include "read.h"
#include "options.h"

using namespace std;

class Stats{
public:
    // this @guessedCycles parameter should be calculated using the first several records
    Stats(Options* opt, int guessedCycles = 0, int bufferMargin = 1024);
    ~Stats();
    int getCycles();
    long getReads();
    long getBases();
    long getQ20();
    long getQ30();
    long getGCNumber();
    // by default the qualified qual score is Q20 ('5')
    void statRead(Read* r);

    static Stats* merge(vector<Stats*>& list);
    void print();
    void summarize(bool forced = false);
    // a port of JSON report
    void reportJson(ofstream& ofs, string padding);
    // a port of HTML report
    void reporHtmlMedianQualLengthDensity(ofstream& ofs, string filteringType);
    void reporHtmlMedianQualHist(ofstream& ofs, string filteringType);
    void reportHtmlLongReadQC(ofstream& ofs, string filteringType);
    void reportHtmlBasicInfo(ofstream& ofs, string filteringType);
    void reportHtmlQuality(ofstream& ofs, string filteringType);
    void reportHtmlContents(ofstream& ofs, string filteringType);
    void reportHtmlKMER(ofstream& ofs, string filteringType);
    bool isLongRead();
    int getMeanLength();
    void calcLengthHistogram();

public:
    static string list2string(double* list, long size, long* coords);
    template<class T>
    static string list2string(T* list, long size);
    static int base2val(char base);

private:
    void extendBuffer(int newBufLen);
    void makeLengthBins(vector<long>& starts, vector<long>& ends, vector<long>& readCounts, vector<long>& baseCounts);
    void reportJsonLongReadQC(ofstream& ofs, string padding);
    void reportHtmlLengthDistribution(ofstream& ofs, string filteringType);
    void reportHtmlLengthCumulative(ofstream& ofs, string filteringType);
    void reportHtmlReadGCHist(ofstream& ofs, string filteringType);
    void reportHtmlMeanReadQualityHist(ofstream& ofs, string filteringType);
    string makeKmerTD(int i, int j);
    string kmer3(int val);
    string kmer2(int val);

private:
    Options* mOptions;
    long mReads;
    int mEvaluatedSeqLen;
    /* 
    why we use 8 here?
    map A/T/C/G/N to 0~7 by their ASCII % 8:
    'A' % 8 = 1
    'T' % 8 = 4
    'C' % 8 = 3
    'G' % 8 = 7
    'U' % 8 = 5
    'N' % 8 = 6
    */
    struct BaseCycleStat {
        long count;
        long qual;
    };
    struct CycleStat {
        BaseCycleStat base[8];
    };
    CycleStat* mCycleStats;
    long *mKmer;
    long mBaseQualHistogram[128];
    long mMedianReadQualHistogram[128];
    long mMedianReadQualBases[128];
    long mMeanReadQualHistogram[128];
    long mMeanReadQualBases[128];
    long mReadGCHistogram[101];
    long mReadGCBases[101];

    map<string, double*> mQualityCurves;
    map<string, double*> mContentCurves;
    map<string, long> mOverRepSeq;
    map<string, long*> mOverRepSeqDist;

    //qual-length distribution
    vector<int> mQualLength[128];

    int mCycles;
    int mBufLen;
    long mBases;
    long mBaseContents[8];
    long mQ5Total;
    long mQ7Total;
    long mQ10Total;
    long mQ15Total;
    long mQ20Total;
    long mQ30Total;
    long mQ40Total;
    bool summarized;
    long mKmerMax;
    long mKmerMin;
    int mKmerBufLen;
    long mLengthSum;
    vector<int> mLengthVec;
    int mMinLen;
    int mMaxLen;
    int mMedianLen;
    int mN50Len;
    vector<pair<int, int>> mLengthHist;
    bool mNeedCalcLength;
};

#endif
