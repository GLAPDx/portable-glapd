#include <cassert>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <zip.h>

#include "bowtie.h"
#include "glapd.h"
#include "par.h"
#include "signals.h"

#if __EMSCRIPTEN__
#include <emscripten.h>
#else
#define EMSCRIPTEN_KEEPALIVE
#endif

namespace fs = std::filesystem;

const char* workingDirectory = "/tmp";
const char* bowtieIndexPath = "/tmp/index";
const char* derivedRefPath = "/tmp/ref.fa";
const char* derivedTargetListPath = "/tmp/target-list.txt";
const char* derivedBackgroundListPath = "/tmp/background-list.txt";

static std::string s_parPath;

[[noreturn]]
static void die(const char* fmt, ...) {
    // Append \n
    std::string fmtWithNewline = fmt;
    fmtWithNewline += "\n";

    va_list args;
    va_start(args, fmt);
    vfprintf(stderr, fmtWithNewline.c_str(), args);
    va_end(args);

    fflush(stderr);

    std::exit(1);
}

static std::string getParPath() {
    // For dev builds, use external/glapd/GLAPD/Par
    const char* candidate = "external/glapd/GLAPD/Par";
    if (fs::is_directory(candidate))
        return candidate;

    die("Could not determine par path");
}

struct Args {
    std::string targetPath = "";
    std::string backgroundPath = "";
    std::string refName = ""; // when empty, use first target sequence

    unsigned maxNumMismatchesInTarget = 0;
    unsigned maxNumMismatchesInBackground = 2;

    bool includeLoopPrimers = false;
    unsigned numPrimersToGenerate = 10;

    unsigned numThreads = 1;
};

struct Context {
    const Args args;
    std::string resolvedRefName;
    bool hasMultipleTargets = false;
};

std::string renderArgs(const Context& ctx) {
    const Args& args = ctx.args;
    return std::format(
        "refName: {}\n"
        "maxNumMismatchesInTarget: {}\n"
        "hasBackground: {}\n"
        "maxNumMismatchesInBackground: {}\n"
        "includeLoopPrimers: {}\n"
        "numPrimersToGenerate: {}\n"
        "numThreads: {}\n",
        ctx.resolvedRefName,
        args.maxNumMismatchesInTarget,
        !args.backgroundPath.empty(),
        args.maxNumMismatchesInBackground,
        args.includeLoopPrimers,
        args.numPrimersToGenerate,
        args.numThreads);
}

unsigned parseUintArg(const char* name, const char* value) {
    try {
        return std::stoul(value);
    } catch (const std::exception&) {
        die("Illegal value for --%s", name);
    }
}

Args parseArgs(int argc, char* argv[]) {
    Args args;

    for (int i = 1; i < argc; i++)
    {
        const std::string_view arg = argv[i];
        if (arg == "--target") {
            if (i + 1 >= argc)
                die("Missing argument value --target");
            const char* val = argv[++i];
            args.targetPath = val;
        } else if (arg == "--ref") {
            if (i + 1 >= argc)
                die("Missing argument value --ref");
            const char* val = argv[++i];
            args.refName = val;
        } else if (arg == "--background") {
            if (i + 1 >= argc)
                die("Missing argument value --background");
            args.backgroundPath = argv[++i];
        } else if (arg == "--maxNumMismatchesInTarget") {
            if (i + 1 >= argc)
                die("Missing argument value --maxNumMismatchesInTarget");
            const char* val = argv[++i];
            args.maxNumMismatchesInTarget = parseUintArg("maxNumMismatchesInTarget", val);
        } else if (arg == "--maxNumMismatchesInBackground") {
            if (i + 1 >= argc)
                die("Missing argument value --maxNumMismatchesInBackground");
            const char* val = argv[++i];
            args.maxNumMismatchesInBackground = parseUintArg("maxNumMismatchesInBackground", val);
        } else if (arg == "--includeLoopPrimers") {
            args.includeLoopPrimers = true;
        } else if (arg == "--numPrimersToGenerate") {
            if (i + 1 >= argc)
                die("Missing argument value --numPrimersToGenerate");
            const char* val = argv[++i];
            args.numPrimersToGenerate = parseUintArg("numPrimersToGenerate", val);
        } else if (arg == "--numThreads") {
            if (i + 1 >= argc)
                die("Missing argument value --numThreads");
            const char* val = argv[++i];
            args.numThreads = parseUintArg("numThreads", val);
        } else {
            die("Unknown argument: %s", arg.data());
        }
    }

    return args;
}

// Returns the first word of the line (delimited by space, tab or line break)
// "foo bar baz" -> "foo"
static std::string_view getFirstWord(const std::string_view& line) {
    size_t end = line.find_first_of(" \t\r\n");
    if (end == std::string::npos)
        return line;
    return line.substr(0, end);
}

// Extract the sequence ID (first whitespace-delimited token after '>') from a
// FASTA header line.
// ">foo bar baz" -> "foo"
static std::string parseFastaHeaderName(const std::string& headerLine) {
    // Strip leading '>'
    assert(headerLine[0] == '>');
    return std::string(getFirstWord(headerLine.substr(1)));
}

// Split target FASTA into a single-record ref.fa (matching refName, or the
// first record if refName is empty) and a name list of the other records.
// Returns the name actually used as ref.
static std::string splitTargetFasta(const std::string& targetPath,
                                    const std::string& refName,
                                    const std::string& refOutPath,
                                    const std::string& targetListOutPath,
                                    size_t& numTargetsTotal) {
    std::ifstream in(targetPath);
    if (!in)
        die("Cannot open target file: %s", targetPath.c_str());

    // Read FASTA sequences into flat map name -> seq
    std::vector<std::pair<std::string, std::string>> records;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty())
            continue;
        if (line[0] == '>') {
            records.emplace_back(line, std::string());
        } else {
            if (records.empty())
                die("Target FASTA does not start with a header line");
            records.back().second += line;
            records.back().second += '\n';
        }
    }

    if (records.empty())
        die("Target FASTA contains no sequences");

    // Find the ref seq
    size_t refIndex = 0;
    std::string resolvedRefName;
    if (refName.empty()) {
        resolvedRefName = parseFastaHeaderName(records[0].first);
    } else {
        const std::string_view refID = getFirstWord(refName);
        bool found = false;
        for (size_t i = 0; i < records.size(); i++) {
            if (parseFastaHeaderName(records[i].first) == refID) {
                refIndex = i;
                found = true;
                break;
            }
        }
        if (!found)
            die("Ref sequence '%s' not found in target FASTA", refName.c_str());
        resolvedRefName = refName;
    }

    // Write ref.fa with just the chosen record.
    {
        std::ofstream refOut(refOutPath);
        if (!refOut)
            die("Cannot write ref file: %s", refOutPath.c_str());
        refOut << records[refIndex].first << '\n' << records[refIndex].second;
    }

    // Write target-list.txt with all other names.
    {
        std::ofstream listOut(targetListOutPath);
        if (!listOut)
            die("Cannot write target list: %s", targetListOutPath.c_str());
        for (size_t i = 0; i < records.size(); i++) {
            if (i == refIndex)
                continue;
            listOut << parseFastaHeaderName(records[i].first) << '\n';
        }
        numTargetsTotal = records.size();
    }

    return resolvedRefName;
}

// Write a name list (one ID per line) by reading FASTA headers.
static void writeNameListFromFasta(const std::string& fastaPath, const std::string& listOutPath) {
    std::ifstream in(fastaPath);
    if (!in)
        die("Cannot open FASTA file: %s", fastaPath.c_str());
    std::ofstream out(listOutPath);
    if (!out)
        die("Cannot write name list: %s", listOutPath.c_str());

    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (!line.empty() && line[0] == '>')
            out << parseFastaHeaderName(line) << '\n';
    }
}

void prepareInputs(Context& ctx) {
    notify_about_to_start_phase("prepareInputs");

    const Args& args = ctx.args;

    size_t numTargetsTotal = 0;
    ctx.resolvedRefName = splitTargetFasta(
        args.targetPath,
        args.refName,
        derivedRefPath,
        derivedTargetListPath,
        numTargetsTotal);
    ctx.hasMultipleTargets = numTargetsTotal > 1;
    std::println("Found {} target sequences, using {} as ref", numTargetsTotal, ctx.resolvedRefName);

    if (!args.backgroundPath.empty())
        writeNameListFromFasta(args.backgroundPath, derivedBackgroundListPath);
}

void buildBowtieIndex(const Args& args) {
    notify_about_to_start_phase("buildBowtieIndex");

    // bowtie_build accepts a comma-separated list of FASTA files.
    std::string fastaList = args.targetPath;
    if (!args.backgroundPath.empty()) {
        fastaList += ',';
        fastaList += args.backgroundPath;
    }

    std::vector<const char*> bowtieArgs {
        "bowtie-build", // program name
        fastaList.c_str(),
        bowtieIndexPath,
    };

    bowtie_build(bowtieArgs.size(), bowtieArgs.data());
}

void generateSingleRegionPrimers(const Args& args) {
    notify_about_to_start_phase("generateSingleRegionPrimers");

    std::cout << "Generating single region primers" << std::endl;

    std::vector<const char*> glapdArgs{
        "Single",
        "-in", derivedRefPath,
        "-out", "NAME",
        "-dir", workingDirectory,
        "-par", s_parPath.c_str(),
    };

    if (args.includeLoopPrimers)
        glapdArgs.push_back("-loop");

    glapd_single_main(glapdArgs.size(), glapdArgs.data());
}

void alignSingleRegionPrimers(const Context& ctx) {
    notify_about_to_start_phase("alignSingleRegionPrimers");

    const Args& args = ctx.args;

    std::cout << "Aligning single region primers" << std::endl;

    const std::string misCStr = std::to_string(args.maxNumMismatchesInTarget);
    const std::string misSStr = std::to_string(args.maxNumMismatchesInBackground);
    const std::string numThreadsStr = std::to_string(args.numThreads);

    std::vector<const char*> parplArgs{
        "", // program name, unused
        "--in", "NAME",
        "--ref", derivedRefPath,
        "--dir", workingDirectory,
        "--index", bowtieIndexPath,
        "--mis_c", misCStr.c_str(),
        "--mis_s", misSStr.c_str(),
        "--threads", numThreadsStr.c_str(),
    };

    if (args.includeLoopPrimers)
        parplArgs.push_back("--loop");

    if (ctx.hasMultipleTargets)
    {
        parplArgs.push_back("--common");
        parplArgs.push_back(derivedTargetListPath);
    }

    if (!args.backgroundPath.empty())
    {
        parplArgs.push_back("--specific");
        parplArgs.push_back(derivedBackgroundListPath);
    }

    parpl_main(parplArgs.size(), parplArgs.data());
}

void generateLampPrimerSets(const Context& ctx) {
    notify_about_to_start_phase("generateLampPrimerSets");

    const Args& args = ctx.args;

    std::cout << "Generating LAMP primer sets" << std::endl;

    const std::string numPrimersToGenerateStr = std::to_string(args.numPrimersToGenerate);

    std::vector<const char*> glapdArgs{
        "", // program name, unused
        "-in", "NAME",
        "-ref", derivedRefPath,
        "-dir", workingDirectory,
        "-out", "success.txt",
        "-num", numPrimersToGenerateStr.c_str(),
        "-par", s_parPath.c_str(),
    };

    if (ctx.hasMultipleTargets)
        glapdArgs.push_back("-common");

    if (!args.backgroundPath.empty())
        glapdArgs.push_back("-specific");

    if (args.includeLoopPrimers)
        glapdArgs.push_back("-loop");

    glapd_lamp_main(glapdArgs.size(), glapdArgs.data());
}

static void createFileInZipFromString(zipFile zip, const std::filesystem::path& dst, const std::string& contents)
{
    zipOpenNewFileInZip(zip, dst.string().c_str(), nullptr, nullptr, 0, nullptr, 0, nullptr, Z_DEFLATED, Z_DEFAULT_COMPRESSION);
    zipWriteInFileInZip(zip, contents.c_str(), contents.size());
    zipCloseFileInZip(zip);
}

static void copyFileIntoZip(zipFile zip, const std::filesystem::path& src, const std::filesystem::path& dst)
{
    zipOpenNewFileInZip(zip, dst.string().c_str(), nullptr, nullptr, 0, nullptr, 0, nullptr, Z_DEFLATED, Z_DEFAULT_COMPRESSION);

    // Read file in 1MB chunks
    std::ifstream in(src);
    const size_t bufSize = 1024 * 1024; // 1 MB
    std::unique_ptr<char[]> buf = std::make_unique<char[]>(bufSize);
    while (in) {
        in.read(buf.get(), bufSize);
        const size_t numRead = in.gcount();
        zipWriteInFileInZip(zip, buf.get(), numRead);
    }

    zipCloseFileInZip(zip);
}

static void createWorkspaceZip(const Context& ctx) {
    notify_about_to_start_phase("createWorkspaceZip");

    const Args& args = ctx.args;

    zipFile zip = zipOpen("workspace.zip", APPEND_STATUS_CREATE);

    // Inputs
    createFileInZipFromString(zip, "inputs/options.txt", renderArgs(ctx));
    copyFileIntoZip(zip, args.targetPath, "inputs/target.fasta");
    if (!args.backgroundPath.empty())
        copyFileIntoZip(zip, args.backgroundPath, "inputs/background.fasta");

    // Derived
    copyFileIntoZip(zip, derivedRefPath, "derived/ref.fa");
    copyFileIntoZip(zip, derivedTargetListPath, "derived/target-list.txt");
    if (!args.backgroundPath.empty())
        copyFileIntoZip(zip, derivedBackgroundListPath, "derived/background-list.txt");

    // Outputs

    // Bowtie Index
    copyFileIntoZip(zip, "/tmp/index.1.ebwt", "outputs/index/index.1.ebwt");
    copyFileIntoZip(zip, "/tmp/index.2.ebwt", "outputs/index/index.2.ebwt");
    copyFileIntoZip(zip, "/tmp/index.3.ebwt", "outputs/index/index.3.ebwt");
    copyFileIntoZip(zip, "/tmp/index.4.ebwt", "outputs/index/index.4.ebwt");
    copyFileIntoZip(zip, "/tmp/index.rev.1.ebwt", "outputs/index/index.rev.1.ebwt");
    copyFileIntoZip(zip, "/tmp/index.rev.2.ebwt", "outputs/index/index.rev.2.ebwt");

    // Inner
    copyFileIntoZip(zip, "/tmp/Inner/NAME", "outputs/Inner/NAME");
    copyFileIntoZip(zip, "/tmp/Inner/NAME_Inner.bowtie", "outputs/Inner/NAME_Inner.bowtie");
    copyFileIntoZip(zip, "/tmp/Inner/NAME-common_list.txt", "outputs/Inner/NAME-common_list.txt");
    copyFileIntoZip(zip, "/tmp/Inner/NAME-common.txt", "outputs/Inner/NAME-common.txt");
    copyFileIntoZip(zip, "/tmp/Inner/NAME-specific.txt", "outputs/Inner/NAME-specific.txt");

    // Outer
    copyFileIntoZip(zip, "/tmp/Outer/NAME", "outputs/Outer/NAME");
    copyFileIntoZip(zip, "/tmp/Outer/NAME_Outer.bowtie", "outputs/Outer/NAME_Outer.bowtie");
    copyFileIntoZip(zip, "/tmp/Outer/NAME-common.txt", "outputs/Outer/NAME-common.txt");
    copyFileIntoZip(zip, "/tmp/Outer/NAME-specific.txt", "outputs/Outer/NAME-specific.txt");

    // Loop
    if (args.includeLoopPrimers)
    {
        copyFileIntoZip(zip, "/tmp/Loop/NAME", "outputs/Loop/NAME");
        copyFileIntoZip(zip, "/tmp/Loop/NAME_Loop.bowtie", "outputs/Loop/NAME_Loop.bowtie");
        copyFileIntoZip(zip, "/tmp/Loop/NAME-common.txt", "outputs/Loop/NAME-common.txt");
        copyFileIntoZip(zip, "/tmp/Loop/NAME-specific.txt", "outputs/Loop/NAME-specific.txt");
    }

    copyFileIntoZip(zip, "success.txt", "outputs/success.txt");

    // Logs?!

    zipClose(zip, nullptr);
}

static void runGlapd(const Args& args)
{
    Context ctx { args };
    prepareInputs(ctx);
    buildBowtieIndex(ctx.args);
    generateSingleRegionPrimers(ctx.args);
    alignSingleRegionPrimers(ctx);
    generateLampPrimerSets(ctx);
    createWorkspaceZip(ctx);
}

static bool isValidFile(const std::string& path) {
    return !path.empty() && fs::is_regular_file(path);
}

int main(int argc, char* argv[])
{
    try {
        s_parPath = getParPath();

        const Args args = parseArgs(argc, argv);

        // Verify arguments
        if (!isValidFile(args.targetPath))
            die("Invalid target path");
        if (!args.backgroundPath.empty() && !isValidFile(args.backgroundPath))
            die("Invalid background path");

        // Run GLAPD
        const auto startTime = std::chrono::steady_clock::now();
        runGlapd(args);
        const auto endTime = std::chrono::steady_clock::now();
        const auto duration = std::chrono::duration_cast<std::chrono::seconds>(endTime - startTime);
        std::printf("Done. Took %lli seconds in total\n", duration.count());

        return 0;
    } catch (const std::exception& e) {
        std::printf("Unhandled exception: %s\n", e.what());
        return 1;
    }
}
