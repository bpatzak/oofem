/*
 * Unit tests of the text input reader (OOFEMTXTDataReader): the output file name on the first line
 * of an input file.
 */
#include "oofemtxtdatareader.h"

#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>

using namespace oofem;

namespace {
/// Writes an input file with the given first line and line ending and returns the output file name read from it.
std::string readOutputFileName(const std::string &firstLine, const std::string &eol)
{
    // catch_discover_tests runs every TEST_CASE in its own process, and ctest --parallel runs them at
    // the same time: a per-process random tag keeps the files of concurrent tests apart.
    static const auto processTag = std::random_device {}();
    static int counter = 0;
    auto path = std::filesystem::temp_directory_path() /
                ( "oofem_test_txtdatareader_" + std::to_string(processTag) + "_" + std::to_string(counter++) + ".in" );
    {
        std::ofstream f(path, std::ios::binary); // binary: keep the line endings as given
        f << firstLine << eol << "data reader test" << eol << "LinearStatic nsteps 1" << eol;
    }
    OOFEMTXTDataReader reader(path.string() );
    std::filesystem::remove(path);
    return reader.giveOutputFileName();
}
} // end anonymous namespace

TEST_CASE("txt: output file name without blanks or carriage return", "[datareader][txt]")
{
    CHECK(readOutputFileName("test.out", "\n") == "test.out");
    // input saved with Windows line endings
    CHECK(readOutputFileName("test.out", "\r\n") == "test.out");
    // blanks before and after the name
    CHECK(readOutputFileName("test.out ", "\n") == "test.out");
    CHECK(readOutputFileName(" \ttest.out\t ", "\r\n") == "test.out");
    // blanks inside the name are kept
    CHECK(readOutputFileName("my test.out", "\n") == "my test.out");
    CHECK(readOutputFileName("dir/my test.out \r", "\n") == "dir/my test.out");
}
