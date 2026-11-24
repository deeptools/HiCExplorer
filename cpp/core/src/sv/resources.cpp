#include "hicx/sv/resources.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#if defined(__APPLE__)
#include <mach-o/dyld.h>
#endif
#if defined(__linux__)
#include <unistd.h>
#endif

#include "hicx/fasta_reader.hpp"
#include "hicx/gz_text.hpp"

namespace hicx::sv {
namespace {

namespace fs = std::filesystem;

std::vector<std::string> split(const std::string& text, char sep) {
    std::vector<std::string> out;
    std::size_t begin = 0;
    while (begin <= text.size()) {
        const std::size_t end = text.find(sep, begin);
        out.push_back(text.substr(begin, end == std::string::npos ? std::string::npos : end - begin));
        if (end == std::string::npos) {
            break;
        }
        begin = end + 1;
    }
    return out;
}

std::string trim(const std::string& text) {
    std::size_t b = 0;
    std::size_t e = text.size();
    while (b < e && (text[b] == ' ' || text[b] == '\r' || text[b] == '\t')) {
        ++b;
    }
    while (e > b && (text[e - 1] == ' ' || text[e - 1] == '\r' || text[e - 1] == '\t')) {
        --e;
    }
    return text.substr(b, e - b);
}

std::string lower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

bool known_class(const std::string& cls) {
    return cls == kClassVector || cls == kClassVirus || cls == kClassTransgene || cls == kClassTag ||
           cls == kClassTransposon || cls == kClassOther;
}

// SHA-256 (FIPS 180-4).
struct Sha256 {
    std::array<std::uint32_t, 8> h{0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                   0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    std::array<unsigned char, 64> block{};
    std::size_t filled = 0;
    std::uint64_t total = 0;

    static std::uint32_t rotr(std::uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }

    void compress() {
        static const std::array<std::uint32_t, 64> k = {
            0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
            0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
            0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
            0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
            0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
            0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
            0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
            0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
        std::array<std::uint32_t, 64> w{};
        for (int i = 0; i < 16; ++i) {
            w[static_cast<std::size_t>(i)] = (static_cast<std::uint32_t>(block[static_cast<std::size_t>(4 * i)]) << 24) |
                                             (static_cast<std::uint32_t>(block[static_cast<std::size_t>(4 * i + 1)]) << 16) |
                                             (static_cast<std::uint32_t>(block[static_cast<std::size_t>(4 * i + 2)]) << 8) |
                                             static_cast<std::uint32_t>(block[static_cast<std::size_t>(4 * i + 3)]);
        }
        for (std::size_t i = 16; i < 64; ++i) {
            const std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        std::array<std::uint32_t, 8> v = h;
        for (std::size_t i = 0; i < 64; ++i) {
            const std::uint32_t s1 = rotr(v[4], 6) ^ rotr(v[4], 11) ^ rotr(v[4], 25);
            const std::uint32_t ch = (v[4] & v[5]) ^ (~v[4] & v[6]);
            const std::uint32_t t1 = v[7] + s1 + ch + k[i] + w[i];
            const std::uint32_t s0 = rotr(v[0], 2) ^ rotr(v[0], 13) ^ rotr(v[0], 22);
            const std::uint32_t maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            const std::uint32_t t2 = s0 + maj;
            v[7] = v[6];
            v[6] = v[5];
            v[5] = v[4];
            v[4] = v[3] + t1;
            v[3] = v[2];
            v[2] = v[1];
            v[1] = v[0];
            v[0] = t1 + t2;
        }
        for (std::size_t i = 0; i < 8; ++i) {
            h[i] += v[i];
        }
    }

    void update(const unsigned char* data, std::size_t size) {
        total += size;
        for (std::size_t i = 0; i < size; ++i) {
            block[filled++] = data[i];
            if (filled == 64) {
                compress();
                filled = 0;
            }
        }
    }

    std::string finish() {
        const std::uint64_t bits = total * 8;
        const unsigned char one = 0x80;
        update(&one, 1);
        const unsigned char zero = 0;
        while (filled != 56) {
            update(&zero, 1);
        }
        for (int i = 7; i >= 0; --i) {
            const auto byte = static_cast<unsigned char>(bits >> (8 * i));
            update(&byte, 1);
        }
        static const char* digits = "0123456789abcdef";
        std::string out;
        for (const std::uint32_t word : h) {
            for (int i = 3; i >= 0; --i) {
                const auto byte = static_cast<unsigned char>(word >> (8 * i));
                out += digits[byte >> 4];
                out += digits[byte & 15];
            }
        }
        return out;
    }
};

const std::vector<std::string>& column_names() {
    static const std::vector<std::string> names = {"name",    "build",     "type",    "class",    "species",
                                                   "file",    "source",    "accession", "licence", "checksum"};
    return names;
}

std::string dash_to_empty(const std::string& value) { return value == "-" ? std::string() : value; }

}  // namespace

// ---------------------------------------------------------------------------------------------

std::string guess_build(const std::vector<std::string>& names, const std::vector<std::int64_t>& lengths) {
    for (std::size_t i = 0; i < names.size() && i < lengths.size(); ++i) {
        if (names[i] != "chr1" && names[i] != "1") {
            continue;
        }
        switch (lengths[i]) {
            case 249250621: return "hg19";
            case 248956422: return "hg38";
            case 248387328: return "chm13";
            case 195471971: return "mm10";
            case 195154279: return "mm39";
            default: return "";
        }
    }
    return "";
}

std::string species_of_build(const std::string& build) {
    if (build == "hg19" || build == "hg38" || build == "chm13") {
        return "human";
    }
    if (build == "mm10" || build == "mm39") {
        return "mouse";
    }
    return "";
}

bool is_known_build(const std::string& build) {
    return build == "hg19" || build == "hg38" || build == "chm13" || build == "mm10" || build == "mm39";
}

std::string sha256_hex(std::string_view data) {
    Sha256 sha;
    sha.update(reinterpret_cast<const unsigned char*>(data.data()), data.size());
    return sha.finish();
}

std::string sha256_file_hex(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("cannot read '" + path + "'");
    }
    Sha256 sha;
    std::vector<char> buffer(1 << 16);
    while (in) {
        in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        sha.update(reinterpret_cast<const unsigned char*>(buffer.data()), static_cast<std::size_t>(in.gcount()));
    }
    return sha.finish();
}

// ---------------------------------------------------------------------------------------------
// Manifest.

ResourceManifest ResourceManifest::parse(const std::string& text, const std::string& directory) {
    ResourceManifest manifest;
    manifest.directory_ = directory;
    std::istringstream in(text);
    std::string line;
    std::size_t number = 0;
    bool header_seen = false;
    std::set<std::tuple<std::string, std::string, std::string>> seen;
    const auto fail = [&](const std::string& what) {
        throw std::runtime_error("manifest " + directory + "/manifest.tsv, line " + std::to_string(number) + ": " +
                                 what);
    };
    while (std::getline(in, line)) {
        ++number;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line[0] == '#') {
            continue;
        }
        const std::vector<std::string> fields = split(line, '\t');
        if (!header_seen) {
            if (fields != column_names()) {
                std::string expected;
                for (const std::string& c : column_names()) {
                    expected += (expected.empty() ? "" : ", ") + c;
                }
                fail("the header line must be: " + expected);
            }
            header_seen = true;
            continue;
        }
        if (fields.size() != column_names().size()) {
            fail("expected " + std::to_string(column_names().size()) + " tab separated columns, found " +
                 std::to_string(fields.size()));
        }
        ResourceEntry e;
        e.name = fields[0];
        e.build = fields[1];
        e.type = fields[2];
        e.cls = dash_to_empty(fields[3]);
        e.species = dash_to_empty(fields[4]);
        e.file = fields[5];
        e.source = dash_to_empty(fields[6]);
        e.accession = dash_to_empty(fields[7]);
        e.licence = dash_to_empty(fields[8]);
        e.checksum = fields[9];
        if (e.name.empty() || e.name == "-" || e.name.find_first_of(" ,:") != std::string::npos) {
            fail("the name must not be empty or contain space, ',' or ':'");
        }
        if (e.build != "all" && !is_known_build(e.build)) {
            fail("unknown build '" + e.build + "' (hg19, hg38, chm13, mm10, mm39 or all)");
        }
        if (e.type != "regions" && e.type != "sequences") {
            fail("unknown type '" + e.type + "' (regions or sequences)");
        }
        if (e.type == "regions" && e.build == "all") {
            fail("a regions resource needs a build");
        }
        if (e.type == "regions" ? (!e.cls.empty() && e.cls != "interest" && e.cls != "problem")
                                : (!e.cls.empty() && !known_class(e.cls))) {
            fail("unknown class '" + e.cls + "'" + (e.type == "regions" ? " (interest or problem for regions)" : ""));
        }
        if (e.file.empty() || e.file == "-" || e.file[0] == '/' || e.file.find("..") != std::string::npos) {
            fail("the file must be a relative path inside the resource folder");
        }
        if (e.checksum.rfind("sha256:", 0) != 0 || e.checksum.size() != 7 + 64) {
            fail("the checksum must be sha256: and 64 hex digits");
        }
        if (!seen.emplace(e.name, e.build, e.species).second) {
            fail("duplicate entry " + e.name + " (" + e.build + ")");
        }
        manifest.entries_.push_back(std::move(e));
    }
    if (!header_seen) {
        throw std::runtime_error("manifest " + directory + "/manifest.tsv has no header line");
    }
    return manifest;
}

ResourceManifest ResourceManifest::load(const std::string& directory) {
    const std::string path = directory + "/manifest.tsv";
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("cannot read '" + path + "'");
    }
    std::ostringstream text;
    text << in.rdbuf();
    return parse(text.str(), directory);
}

std::vector<const ResourceEntry*> ResourceManifest::find(const std::string& name, const std::string& build) const {
    std::vector<const ResourceEntry*> out;
    // the group alias: every region entry of the role problem of the build, when no entry has the name
    const bool alias = name == kProblemRegionsAlias &&
                       std::none_of(entries_.begin(), entries_.end(), [&](const ResourceEntry& e) { return e.name == name; });
    for (const ResourceEntry& e : entries_) {
        if (alias) {
            if (e.type == "regions" && e.cls == "problem" && (e.build == "all" || (!build.empty() && e.build == build))) {
                out.push_back(&e);
            }
            continue;
        }
        if (e.name == name && (e.build == "all" || (!build.empty() && e.build == build))) {
            out.push_back(&e);
        }
    }
    return out;
}

std::string ResourceManifest::path_of(const ResourceEntry& entry) const { return directory_ + "/" + entry.file; }

void ResourceManifest::verify(const ResourceEntry& entry) const {
    const std::string path = path_of(entry);
    if (!fs::exists(path)) {
        throw std::runtime_error("resource " + entry.name + " (" + entry.build + "): file '" + path +
                                 "' is missing");
    }
    const std::string actual = "sha256:" + sha256_file_hex(path);
    if (actual != entry.checksum) {
        throw std::runtime_error("resource " + entry.name + " (" + entry.build + "): the checksum of '" + path +
                                 "' is " + actual + ", the manifest has " + entry.checksum);
    }
}

std::string ResourceManifest::describe() const {
    std::string out;
    for (const ResourceEntry& e : entries_) {
        out += (out.empty() ? "" : ", ") + e.name + " (" + e.build + ", " + e.type + ")";
    }
    return out.empty() ? std::string("none") : out;
}

std::string executable_directory() {
    std::string path;
#if defined(__linux__)
    std::array<char, 4096> buffer{};
    const ssize_t n = ::readlink("/proc/self/exe", buffer.data(), buffer.size() - 1);
    if (n > 0) {
        path.assign(buffer.data(), static_cast<std::size_t>(n));
    }
#elif defined(__APPLE__)
    std::array<char, 4096> buffer{};
    std::uint32_t size = static_cast<std::uint32_t>(buffer.size());
    if (_NSGetExecutablePath(buffer.data(), &size) == 0) {
        path = buffer.data();
    }
#endif
    if (path.empty()) {
        return "";
    }
    std::error_code ec;
    const fs::path canonical = fs::weakly_canonical(fs::path(path), ec);
    return (ec ? fs::path(path) : canonical).parent_path().string();
}

std::string find_resource_directory(const std::string& option) {
    const auto has_manifest = [](const std::string& dir) { return fs::exists(fs::path(dir) / "manifest.tsv"); };
    if (!option.empty()) {
        if (!has_manifest(option)) {
            throw std::runtime_error("--resourceDir '" + option + "' has no manifest.tsv");
        }
        return option;
    }
    if (const char* env = std::getenv("HICX_SV_RESOURCES"); env != nullptr && *env != '\0') {
        if (!has_manifest(env)) {
            throw std::runtime_error(std::string("HICX_SV_RESOURCES='") + env + "' has no manifest.tsv");
        }
        return env;
    }
    std::vector<std::string> tried;
    const std::string bin = executable_directory();
    if (!bin.empty()) {
        for (const char* relative : {"/../share/hicexplorer/sv_resources", "/../../../data/sv_resources"}) {
            const std::string candidate = (fs::path(bin + relative)).lexically_normal().string();
            if (has_manifest(candidate)) {
                return candidate;
            }
            tried.push_back(candidate);
        }
    }
    std::string list;
    for (const std::string& t : tried) {
        list += " " + t;
    }
    throw std::runtime_error(
        "the resource folder (manifest.tsv) was not found; give --resourceDir or set HICX_SV_RESOURCES; looked in" +
        (list.empty() ? std::string(" nothing (the executable path is unknown)") : list));
}

std::vector<ResourceRequest> parse_resource_spec(const std::vector<std::string>& tokens,
                                                 const std::string& default_build) {
    std::vector<ResourceRequest> out;
    std::string build = default_build;
    for (const std::string& token : tokens) {
        for (std::string item : split(token, ',')) {
            item = trim(item);
            if (item.empty()) {
                continue;
            }
            const std::size_t colon = item.find(':');
            if (colon != std::string::npos) {
                build = item.substr(0, colon);
                item = item.substr(colon + 1);
                if (!is_known_build(build)) {
                    throw std::runtime_error("unknown build '" + build + "' in the resource '" + token +
                                             "' (hg19, hg38, chm13, mm10, mm39)");
                }
                if (item.empty()) {
                    continue;  // "hg38:" before the next item
                }
            }
            out.push_back(ResourceRequest{build, item});
        }
    }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Regions.

void RegionSet::add(const std::string& chrom, std::int64_t begin, std::int64_t end) {
    if (end > begin) {
        intervals_.push_back(Interval{chrom, begin, end});
    }
}

void RegionSet::finish() {
    std::sort(intervals_.begin(), intervals_.end(), [](const Interval& a, const Interval& b) {
        return std::tie(a.chrom, a.begin, a.end) < std::tie(b.chrom, b.begin, b.end);
    });
    std::vector<Interval> merged;
    for (Interval& i : intervals_) {
        if (!merged.empty() && merged.back().chrom == i.chrom && i.begin <= merged.back().end) {
            merged.back().end = std::max(merged.back().end, i.end);
        } else {
            merged.push_back(std::move(i));
        }
    }
    intervals_ = std::move(merged);
}

bool RegionSet::contains(const std::string& chrom, std::int64_t pos) const {
    return overlaps(chrom, pos, pos + 1);
}

bool RegionSet::overlaps(const std::string& chrom, std::int64_t begin, std::int64_t end) const {
    // first interval that begins at or after `end` on this chromosome or later; the one before it
    // is the last that can begin before `end`
    auto it = std::partition_point(intervals_.begin(), intervals_.end(), [&](const Interval& i) {
        return std::tie(i.chrom, i.begin) < std::tie(chrom, end);
    });
    if (it == intervals_.begin()) {
        return false;
    }
    --it;
    return it->chrom == chrom && it->end > begin;
}

void RegionSet::merge(const RegionSet& other) {
    intervals_.insert(intervals_.end(), other.intervals_.begin(), other.intervals_.end());
    finish();
}

std::int64_t RegionSet::bases() const {
    std::int64_t total = 0;
    for (const Interval& i : intervals_) {
        total += i.end - i.begin;
    }
    return total;
}

BedStats load_bed(const std::string& path, const std::vector<std::string>& names,
                  const std::vector<std::int64_t>& lengths, RegionSet& into, const std::string& label) {
    const std::string shown = label.empty() ? path : label;
    std::map<std::string, std::int64_t> length_of;
    for (std::size_t i = 0; i < names.size() && i < lengths.size(); ++i) {
        length_of.emplace(names[i], lengths[i]);
    }
    text::LineReader reader(path);
    BedStats stats;
    std::string line;
    std::size_t number = 0;
    std::set<std::string> missing;
    RegionSet local;
    while (reader.next(line)) {
        ++number;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line[0] == '#' || line.rfind("track", 0) == 0 || line.rfind("browser", 0) == 0) {
            continue;
        }
        const std::vector<std::string> fields = split(line, '\t');
        if (fields.size() < 3) {
            throw std::runtime_error(shown + ", line " + std::to_string(number) +
                                     ": a BED line needs at least three tab separated columns");
        }
        std::int64_t begin = 0;
        std::int64_t end = 0;
        try {
            std::size_t used = 0;
            begin = std::stoll(fields[1], &used);
            if (used != fields[1].size()) {
                throw std::invalid_argument("");
            }
            end = std::stoll(fields[2], &used);
            if (used != fields[2].size()) {
                throw std::invalid_argument("");
            }
        } catch (const std::exception&) {
            throw std::runtime_error(shown + ", line " + std::to_string(number) + ": start and end must be integers");
        }
        if (begin < 0 || end < begin) {
            throw std::runtime_error(shown + ", line " + std::to_string(number) + ": invalid interval");
        }
        ++stats.intervals;
        const auto found = length_of.find(fields[0]);
        if (found == length_of.end()) {
            ++stats.unknown_chrom;
            missing.insert(fields[0]);
            continue;
        }
        if (begin >= found->second) {
            ++stats.clipped;
            continue;
        }
        if (end > found->second) {
            ++stats.clipped;
            end = found->second;
        }
        ++stats.kept;
        local.add(fields[0], begin, end);
    }
    if (stats.intervals > 0 && stats.unknown_chrom == stats.intervals) {
        std::string some;
        for (const std::string& m : missing) {
            if (some.size() > 60) {
                some += ", ...";
                break;
            }
            some += (some.empty() ? "" : ", ") + m;
        }
        std::string header_names;
        for (std::size_t i = 0; i < names.size() && i < 4; ++i) {
            header_names += (header_names.empty() ? "" : ", ") + names[i];
        }
        throw std::runtime_error(shown + ": none of its " + std::to_string(stats.intervals) +
                                 " intervals is on a chromosome of the header (BED: " + some + "; header: " +
                                 header_names + "): wrong chromosome naming or genome build");
    }
    const std::int64_t known = stats.intervals - stats.unknown_chrom;
    if (known > 0 && stats.clipped * 20 > known) {
        throw std::runtime_error(shown + ": " + std::to_string(stats.clipped) + " of " + std::to_string(known) +
                                 " intervals end beyond the chromosome: wrong genome build");
    }
    into.merge(local);
    return stats;
}

// ---------------------------------------------------------------------------------------------
// Sequence records.

void parse_library_header(const std::string& name, const std::string& header, LibraryRecord& record) {
    std::istringstream in(header);
    std::string word;
    in >> word;  // the name
    while (in >> word) {
        const std::size_t eq = word.find('=');
        if (eq == std::string::npos || eq == 0) {
            continue;
        }
        const std::string key = word.substr(0, eq);
        const std::string value = word.substr(eq + 1);
        if (key == "class") {
            if (!known_class(value)) {
                throw std::runtime_error("library record '" + name + "': unknown class '" + value +
                                         "' (vector, virus, transgene, tag, transposon, other)");
            }
            record.cls = value;
            record.has_metadata = true;
        } else if (key == "use") {
            const std::size_t dash = value.find('-');
            std::int64_t start = 0;
            std::int64_t stop = 0;
            bool ok = dash != std::string::npos && dash > 0 && dash + 1 < value.size();
            if (ok) {
                try {
                    std::size_t u1 = 0;
                    std::size_t u2 = 0;
                    start = std::stoll(value.substr(0, dash), &u1);
                    stop = std::stoll(value.substr(dash + 1), &u2);
                    ok = u1 == dash && u2 == value.size() - dash - 1;
                } catch (const std::exception&) {
                    ok = false;
                }
            }
            if (!ok || start < 1 || stop < start) {
                throw std::runtime_error("library record '" + name + "': use=" + value +
                                         " is not START-END with 1 <= START <= END");
            }
            if (stop > static_cast<std::int64_t>(record.sequence.size())) {
                throw std::runtime_error("library record '" + name + "': use=" + value + " ends beyond the record (" +
                                         std::to_string(record.sequence.size()) + " bases)");
            }
            record.use_begin = start - 1;
            record.use_end = stop;
            record.use_set = true;
            record.has_metadata = true;
        } else if (key == "species") {
            record.species = value;
            record.has_metadata = true;
        } else if (key == "source") {
            record.source = value;
            record.has_metadata = true;
        }
    }
}

std::vector<LibraryRecord> read_library_fasta(const std::string& path, const std::string& default_class,
                                              const std::string& default_species) {
    std::vector<LibraryRecord> out;
    fasta::read_fasta_headers(path, fasta::looks_gzipped(path),
                              [&](const std::string& name, const std::string& header, const std::string& sequence) {
                                  LibraryRecord r;
                                  r.name = name;
                                  r.sequence = sequence;
                                  parse_library_header(name, header, r);
                                  if (r.cls.empty() && !default_class.empty()) {
                                      r.cls = default_class;
                                      r.has_metadata = true;
                                  }
                                  if (r.species.empty() && !default_species.empty()) {
                                      r.species = default_species;
                                      r.has_metadata = true;
                                  }
                                  out.push_back(std::move(r));
                              });
    return out;
}

std::string effective_class(const LibraryRecord& record, const std::string& sample_species) {
    if (record.cls == kClassTransposon && !record.species.empty() && !sample_species.empty() &&
        lower(record.species) != lower(sample_species)) {
        return kClassForeignTransposon;
    }
    return record.cls;
}

int class_priority(const std::string& cls) {
    if (cls == kClassTransposon) {
        return 0;
    }
    if (cls == kClassVector) {
        return 1;
    }
    if (cls == kClassTransgene) {
        return 2;
    }
    if (cls == kClassTag) {
        return 3;
    }
    if (cls == kClassVirus) {
        return 4;
    }
    if (cls == kClassForeignTransposon) {
        return 6;
    }
    return 5;
}

std::vector<ElementInfo> add_records(LibraryIndex& index, const std::vector<LibraryRecord>& records,
                                     const std::string& sample_species) {
    std::vector<ElementInfo> info;
    info.reserve(records.size());
    for (const LibraryRecord& r : records) {
        ElementInfo e;
        e.cls = effective_class(r, sample_species);
        e.species = r.species;
        e.source = r.source;
        e.use_begin = r.use_begin;
        e.use_end = r.use_end;
        e.use_set = r.use_set;
        index.add(r.name, r.sequence, r.use_begin, r.use_end, class_priority(e.cls));
        info.push_back(std::move(e));
    }
    return info;
}

std::string format_use(const ElementInfo& info, std::int64_t length) {
    if (!info.use_set) {
        return ".";
    }
    return std::to_string(info.use_begin + 1) + "-" + std::to_string(info.use_end < 0 ? length : info.use_end);
}

SequenceClassifier::SequenceClassifier(int kmer, std::string sample_species)
    : index_(kmer), species_(std::move(sample_species)) {}

void SequenceClassifier::add(const std::vector<LibraryRecord>& records) {
    std::vector<ElementInfo> added = add_records(index_, records, species_);
    for (ElementInfo& e : added) {
        info_.push_back(std::move(e));
    }
    empty_ = info_.empty();
}

void SequenceClassifier::finish() { index_.finish(); }

std::optional<ClassLabel> SequenceClassifier::classify(const std::vector<std::string_view>& sequences,
                                                       int min_hits) const {
    std::optional<LibraryHit> best;
    for (const std::string_view s : sequences) {
        if (s.size() < static_cast<std::size_t>(index_.k())) {
            continue;
        }
        const auto hit = index_.search(s, min_hits);
        if (!hit) {
            continue;
        }
        if (!best || hit->kmers > best->kmers ||
            (hit->kmers == best->kmers &&
             class_priority(info_[static_cast<std::size_t>(hit->element)].cls) <
                 class_priority(info_[static_cast<std::size_t>(best->element)].cls))) {
            best = hit;
        }
    }
    if (!best) {
        return std::nullopt;
    }
    const ElementInfo& e = info_[static_cast<std::size_t>(best->element)];
    return ClassLabel{e.cls, index_.name(best->element), e.species, best->kmers};
}

// ---------------------------------------------------------------------------------------------
// Selection.

SelectedResources select_resources(const SelectionRequest& request, const std::vector<std::string>& names,
                                   const std::vector<std::int64_t>& lengths) {
    SelectedResources out;
    out.build = guess_build(names, lengths);
    out.species = !request.species.empty() ? request.species : species_of_build(out.build);

    RegionSet regions;
    const auto note_bed = [&](const std::string& label, const BedStats& s) {
        std::string m = "regions " + label + ": " + std::to_string(s.kept) + " intervals";
        if (s.unknown_chrom > 0) {
            m += ", " + std::to_string(s.unknown_chrom) + " on chromosomes that are not in the header skipped";
        }
        if (s.clipped > 0) {
            m += ", " + std::to_string(s.clipped) + " clipped at the chromosome end";
        }
        out.messages.push_back(m);
    };
    RegionSet problem;
    for (const std::string& file : request.region_files) {
        out.has_regions = true;
        note_bed(file, load_bed(file, names, lengths, regions, file));
    }
    for (const std::string& file : request.problem_files) {
        out.has_problem = true;
        note_bed(file + " (problem)", load_bed(file, names, lengths, problem, file));
    }

    std::optional<ResourceManifest> manifest;
    const auto manifest_ref = [&]() -> const ResourceManifest& {
        if (!manifest) {
            manifest = ResourceManifest::load(find_resource_directory(request.resource_dir));
        }
        return *manifest;
    };
    const auto resolve = [&](const ResourceRequest& item, const char* wanted) {
        const ResourceManifest& m = manifest_ref();
        const std::string build = item.build.empty() ? out.build : item.build;
        std::vector<const ResourceEntry*> found = m.find(item.name, build);
        if (found.empty()) {
            std::string hint;
            if (build.empty()) {
                bool any_build = false;
                for (const ResourceEntry& e : m.entries()) {
                    any_build = any_build || e.name == item.name;
                }
                if (any_build) {
                    hint = " (the build of the header is not recognised: write BUILD:" + item.name + ")";
                }
            }
            throw std::runtime_error("resource '" + item.name + "' for build '" + (build.empty() ? "?" : build) +
                                     "' is not in " + m.directory() + "/manifest.tsv" + hint +
                                     "; available: " + m.describe());
        }
        for (const ResourceEntry* e : found) {
            if (std::string(wanted) != "any" && e->type != wanted) {
                throw std::runtime_error("resource '" + e->name + "' is of the type " + e->type + ", not " + wanted);
            }
            if (e->build != "all" && !out.build.empty() && e->build != out.build) {
                throw std::runtime_error("resource '" + e->name + "' is for the build " + e->build +
                                         ", the header looks like " + out.build);
            }
        }
        return found;
    };
    // an entry is loaded once per purpose (regions, library, classification)
    std::set<std::tuple<const void*, const ResourceEntry*>> loaded;
    const auto load_entries = [&](const std::vector<const ResourceEntry*>& entries,
                                  std::vector<LibraryRecord>* sink) {
        const ResourceManifest& m = manifest_ref();
        for (const ResourceEntry* e : entries) {
            if (!loaded.emplace(sink, e).second) {
                continue;
            }
            m.verify(*e);
            if (e->type == "regions") {
                const bool is_problem = e->cls == "problem";
                (is_problem ? out.has_problem : out.has_regions) = true;
                note_bed(e->name + " (" + e->build + (is_problem ? ", problem" : "") + ")",
                         load_bed(m.path_of(*e), names, lengths, is_problem ? problem : regions, e->name));
            } else {
                std::vector<LibraryRecord> records = read_library_fasta(m.path_of(*e), e->cls, e->species);
                out.messages.push_back("sequences " + e->name + ": " + std::to_string(records.size()) + " records");
                for (LibraryRecord& r : records) {
                    sink->push_back(std::move(r));
                }
            }
        }
    };

    for (const ResourceRequest& item : parse_resource_spec(request.resources, "")) {
        const std::vector<const ResourceEntry*> found = resolve(item, "any");
        load_entries(found, &out.sequences);
    }

    for (const std::string& token : request.classify) {
        std::vector<std::string> named;
        for (const std::string& raw : split(token, ',')) {
            const std::string item = trim(raw);
            if (item.empty()) {
                continue;
            }
            if (fs::is_regular_file(item)) {
                std::vector<LibraryRecord> records = read_library_fasta(item);
                out.messages.push_back("classification sequences " + item + ": " + std::to_string(records.size()) +
                                       " records");
                for (LibraryRecord& r : records) {
                    out.classification.push_back(std::move(r));
                }
            } else if (item == "all") {
                const ResourceManifest& m = manifest_ref();
                std::vector<const ResourceEntry*> every;
                for (const ResourceEntry& e : m.entries()) {
                    if (e.type == "sequences") {
                        every.push_back(&e);
                    }
                }
                load_entries(every, &out.classification);
            } else {
                named.push_back(item);
            }
        }
        for (const ResourceRequest& item : parse_resource_spec(named, "")) {
            load_entries(resolve(item, "sequences"), &out.classification);
        }
    }

    regions.finish();
    problem.finish();
    out.regions = std::move(regions);
    out.problem = std::move(problem);
    if (out.has_regions && out.regions.empty()) {
        throw std::runtime_error("the regions are empty");
    }
    return out;
}

}  // namespace hicx::sv
