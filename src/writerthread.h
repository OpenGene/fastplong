#ifndef WRITER_THREAD_H
#define WRITER_THREAD_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include "writer.h"
#include "options.h"
#include <atomic>
#include <mutex>
#include "singleproducersingleconsumerlist.h"

using namespace std;

struct WriteChunk {
    string* data;
    bool compressed;
};

class WriterThread{
public:
    WriterThread(Options* opt, string filename, bool isSTDOUT = false);
    ~WriterThread();

    void initWriter(string filename1, bool isSTDOUT = false);
    void initBufferLists();

    void cleanup();

    bool isCompleted();
    void output();
    void input(int tid, string* data, bool compressed = false);
    bool setInputCompleted();

    bool isZipped() const { return mWriter1 != NULL && mWriter1->isZipped(); }
    bool shouldCompressInWorker(int tid) const {
        return mWorkerCompress.load(std::memory_order_relaxed) &&
               mPerThreadPending[tid].load(std::memory_order_relaxed) >= 4;
    }
    long bufferLength() {return mBufferLength;};
    string getFilename() {return mFilename;}

private:
    void deleteWriter();

private:
    Writer* mWriter1;
    Options* mOptions;
    string mFilename;

    // for spliting output
    bool mInputCompleted;
    atomic_long mBufferLength;
    atomic_long mUncompressedBytes;
    atomic_bool mWorkerCompress;
    long mLowWaterBytes;
    long mHighWaterBytes;
    atomic_long* mPerThreadPending;
    SingleProducerSingleConsumerList<WriteChunk>** mBufferLists;
    int mWorkingBufferList;
};

#endif