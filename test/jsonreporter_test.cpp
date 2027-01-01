#include <gtest/gtest.h>
#include <sstream>
#include <unistd.h>
#include "../src/jsonreporter.h"

extern string command;

TEST(JsonReporter, escapesCommandWithAndWithoutStats) {
    Options opt;
    opt.seqLen = 0;
    Stats empty(&opt);
    JsonReporter reporter(&opt);

    for(bool summaryOnly : {false, true}) {
        SCOPED_TRACE(summaryOnly);
        opt.jsonFile = testing::TempDir() + "fastplong-json-XXXXXX";
        int fd = mkstemp(&opt.jsonFile[0]);
        ASSERT_NE(-1, fd);
        close(fd);

        const string saved = command;
        command = "fastplong -R run \"A\" \\tmp\t\n\x1f café ";
        Stats* stats = summaryOnly ? nullptr : &empty;
        reporter.report(nullptr, stats, stats);
        command = saved;

        ifstream input(opt.jsonFile);
        ostringstream report;
        report << input.rdbuf();
        remove(opt.jsonFile.c_str());
        EXPECT_NE(string::npos, report.str().find(
            R"("command": "fastplong -R run \"A\" \\tmp\u0009\u000a\u001f café ")"));
    }
}
