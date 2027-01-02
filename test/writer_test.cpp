#include <gtest/gtest.h>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <unistd.h>
#include "writer.h"

namespace {
class WriterTest : public ::testing::Test {
protected:
    Options options;
    std::string filename;

    void SetUp() override {
        char path[] = "writer-XXXXXX.gz";
        int fd = mkstemps(path, 3);
        ASSERT_NE(-1, fd);
        filename = path;
        ASSERT_EQ(0, close(fd));
    }

    void TearDown() override {
        if (!filename.empty()) {
            EXPECT_EQ(0, unlink(filename.c_str()));
        }
    }

    std::string contents() {
        std::ifstream file(filename, std::ios::binary);
        EXPECT_TRUE(file.is_open());
        return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    }

    void expectSingleMember(const std::string& expected) {
        const std::string data = contents();
        auto decoder = libdeflate_alloc_decompressor();
        ASSERT_NE(nullptr, decoder);
        char output[16];
        size_t consumed = 0, produced = 0;
        auto result = libdeflate_gzip_decompress_ex(decoder, data.data(), data.size(),
                                                    output, sizeof(output), &consumed, &produced);
        libdeflate_free_decompressor(decoder);
        ASSERT_EQ(LIBDEFLATE_SUCCESS, result);
        EXPECT_EQ(data.size(), consumed);
        EXPECT_EQ(expected, std::string(output, produced));
    }
};

TEST_F(WriterTest, EmptyGzip) {
    {
        Writer writer(&options, filename, 4);
    }
    expectSingleMember("");
}

TEST_F(WriterTest, ZeroLengthWritesAndFlushes) {
    {
        Writer writer(&options, filename, 4);
        EXPECT_TRUE(writer.write("", 0));
        writer.flush();
        EXPECT_TRUE(writer.writeRaw("", 0));
        writer.flush();
    }
    expectSingleMember("");
}

TEST_F(WriterTest, PreserveBufferedAndPrecompressedOutput) {
    {
        Writer writer(&options, filename, 4);
        EXPECT_TRUE(writer.write("hello", 5));
    }
    expectSingleMember("hello");
    const std::string member = contents();
    {
        Writer writer(&options, filename, 4);
        EXPECT_TRUE(writer.writeRaw(member.data(), member.size()));
    }
    EXPECT_EQ(member, contents());
}
} // namespace
