#include <zlib.h>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <future>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

using Position = std::uint64_t;
using Depth = std::uint32_t;

constexpr std::string_view bitmap_magic = "MCpGBM01";
constexpr std::size_t bitmap_header_size = bitmap_magic.size() + 2 * sizeof(std::uint64_t);

template <typename Integer>
Integer parse_unsigned(std::string_view field) {
    Integer value = 0;
    const auto* end = field.data() + field.size();
    const auto parsed = std::from_chars(field.data(), end, value);
    if (parsed.ec != std::errc() || parsed.ptr != end) {
        throw std::runtime_error("Expected a nonnegative integer: " + std::string(field));
    }
    return value;
}

void split(const std::string& line, std::vector<std::string_view>& fields) {
    fields.clear();
    std::string_view rest(line);
    for (;;) {
        const auto tab = rest.find('\t');
        fields.push_back(rest.substr(0, tab));
        if (tab == std::string_view::npos) {
            return;
        }
        rest.remove_prefix(tab + 1);
    }
}

std::size_t column(const std::vector<std::string_view>& fields,
                   std::initializer_list<std::string_view> names) {
    for (const auto name : names) {
        const auto found = std::find(fields.begin(), fields.end(), name);
        if (found != fields.end()) {
            return static_cast<std::size_t>(found - fields.begin());
        }
    }
    throw std::runtime_error("Missing BED column " + std::string(*names.begin()) + ".");
}

// zlib transparently reads gzip, BGZF and uncompressed text.
class Input {
public:
    explicit Input(const std::string& path) : path_(path), stream_(gzopen(path.c_str(), "rb")) {
        if (stream_ == nullptr) {
            throw std::runtime_error("Could not open " + path + ".");
        }
        if (gzbuffer(stream_, 1 << 20) != 0) {
            gzclose(stream_);
            throw std::runtime_error("Could not allocate an input buffer for " + path + ".");
        }
    }

    Input(const Input&) = delete;
    Input& operator=(const Input&) = delete;

    ~Input() {
        gzclose(stream_);
    }

    bool next(std::string& line) {
        line.clear();
        for (;;) {
            if (cursor_ == end_) {
                const int received = gzread(stream_, buffer_.data(), static_cast<unsigned int>(buffer_.size()));
                if (received <= 0) {
                    int code = Z_OK;
                    const char* detail = gzerror(stream_, &code);
                    if (received < 0 || (code != Z_OK && code != Z_STREAM_END)) {
                        throw std::runtime_error("Could not read " + path_ + ": " + detail);
                    }
                    return !line.empty() && finish(line);
                }
                cursor_ = buffer_.data();
                end_ = cursor_ + received;
            }
            const auto* newline = std::find(cursor_, end_, '\n');
            line.append(cursor_, newline);
            cursor_ = newline;
            if (cursor_ != end_) {
                ++cursor_;
                return finish(line);
            }
        }
    }

    std::string location() const {
        return path_ + ", line " + std::to_string(line_number_);
    }

private:
    bool finish(std::string& line) {
        ++line_number_;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.find('\0') != std::string::npos) {
            throw std::runtime_error(location() + ": NUL in BED record.");
        }
        return true;
    }

    std::string path_;
    gzFile stream_;
    std::array<char, 65536> buffer_{};
    const char* cursor_ = nullptr;
    const char* end_ = nullptr;
    std::size_t line_number_ = 0;
};

template <typename Visit>
void scan_bed(const std::string& path, const std::string& chromosome, bool require_counts,
              std::ostream* header_output, Visit visit) {
    Input input(path);
    std::string line;
    std::vector<std::string_view> fields;
    // The first three columns of the selection mask are fixed.
    std::array<std::size_t, 6> columns{0, 1, 2, 0, 0, 0};
    bool observed_header = false;
    std::optional<Position> previous;

    while (input.next(line)) {
        try {
            if (line.empty() || line.front() == '#') {
                if (require_counts && line.compare(0, 7, "#chrom\t") == 0) {
                    split(line, fields);
                    const std::array<std::size_t, 6> declared{
                        column(fields, {"#chrom"}), column(fields, {"begin", "start"}),
                        column(fields, {"end"}), column(fields, {"cov", "coverage"}),
                        column(fields, {"est_mod_count", "mod_count"}),
                        column(fields, {"est_unmod_count", "unmod_count"}),
                    };
                    if (observed_header && columns != declared) {
                        throw std::runtime_error("BED columns changed within the file.");
                    }
                    columns = declared;
                    observed_header = true;
                }
                if (header_output != nullptr) {
                    *header_output << line << '\n';
                }
                continue;
            }
            if (require_counts && !observed_header) {
                throw std::runtime_error("Expected the pb-CpG-tools BED header before data.");
            }
            split(line, fields);
            const auto start = parse_unsigned<Position>(fields.at(columns[1]));
            const auto end = parse_unsigned<Position>(fields.at(columns[2]));
            if (fields.at(columns[0]) != chromosome || end <= start || end - start != 1 ||
                (previous && start <= *previous)) {
                throw std::runtime_error("Expected unique, sorted, single-base CpGs on " + chromosome + ".");
            }
            previous = start;
            Depth depth = 0;
            if (require_counts) {
                depth = parse_unsigned<Depth>(fields.at(columns[3]));
                const auto modified = parse_unsigned<Depth>(fields.at(columns[4]));
                const auto unmodified = parse_unsigned<Depth>(fields.at(columns[5]));
                if (modified > depth || unmodified != depth - modified) {
                    throw std::runtime_error("Methylated and unmethylated counts must sum to depth.");
                }
            } else if (fields.size() != 3) {
                throw std::runtime_error("Expected exactly three mask BED columns.");
            }

            visit(start, depth, line);
        } catch (const std::exception& error) {
            throw std::runtime_error(input.location() + ": " + error.what());
        }
    }
}

std::vector<std::string> combined_paths(const std::string& list_path) {
    std::ifstream list(list_path);
    if (!list) {
        throw std::runtime_error("Could not open " + list_path + ".");
    }
    std::string line;
    std::vector<std::string> paths;
    std::unordered_set<std::string> unique;
    while (std::getline(list, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line.find('\0') != std::string::npos) {
            throw std::runtime_error("Invalid donor path in " + list_path + ".");
        }
        const auto path = std::filesystem::canonical(line);
        if (!std::filesystem::is_regular_file(path) || !unique.insert(path.string()).second) {
            throw std::runtime_error("Expected one distinct file per donor in " + list_path + ": " + line);
        }
        paths.push_back(path.string());
    }
    if (!list.eof() || paths.empty()) {
        throw std::runtime_error("Expected at least one readable entry in " + list_path + ".");
    }
    return paths;
}

struct MedianSite {
    std::size_t at_or_above = 0;
    Depth maximum_below = 0;
    Depth minimum_at_or_above = std::numeric_limits<Depth>::max();

    void observe(Depth depth, Depth threshold) {
        if (depth >= threshold) {
            ++at_or_above;
            minimum_at_or_above = std::min(minimum_at_or_above, depth);
        } else {
            maximum_below = std::max(maximum_below, depth);
        }
    }

    void merge(const MedianSite& other) {
        at_or_above += other.at_or_above;
        maximum_below = std::max(maximum_below, other.maximum_below);
        minimum_at_or_above = std::min(minimum_at_or_above, other.minimum_at_or_above);
    }

    bool passes(std::size_t donors, Depth threshold) const {
        const auto half = donors / 2;
        if (at_or_above != half || donors % 2 != 0) {
            return at_or_above > half;
        }
        // With an even split the two middle depths straddle the threshold.
        // Absent sites count as zero and thus need no separate observations.
        // Compare distances to avoid adding two depths that could overflow.
        return minimum_at_or_above - threshold >= threshold - maximum_below;
    }
};

using SiteMap = std::unordered_map<Position, MedianSite>;

SiteMap select_sites(const std::vector<std::string>& paths, const std::string& chromosome,
                     Depth threshold, std::size_t workers) {
    const auto accumulate = [&](std::size_t first) {
        SiteMap partial;
        for (std::size_t donor = first; donor < paths.size(); donor += workers) {
            scan_bed(paths[donor], chromosome, true, nullptr,
                     [&](Position start, Depth depth, const std::string&) {
                if (depth > 0) {
                    partial[start].observe(depth, threshold);
                }
            });
        }
        return partial;
    };
    if (workers == 1) {
        return accumulate(0);
    }

    // Each worker reads a disjoint subset of donors. The statistics are
    // additive or extrema, so they can be merged without retaining calls.
    std::vector<std::future<SiteMap>> pending;
    pending.reserve(workers);
    for (std::size_t worker = 0; worker < workers; ++worker) {
        pending.push_back(std::async(std::launch::async, accumulate, worker));
    }
    auto combined = pending.front().get();
    for (std::size_t worker = 1; worker < pending.size(); ++worker) {
        const auto partial = pending[worker].get();
        for (const auto& [start, summary] : partial) {
            auto [found, inserted] = combined.try_emplace(start, summary);
            if (!inserted) {
                found->second.merge(summary);
            }
        }
    }
    return combined;
}

void write_size(std::ostream& output, std::uint64_t value) {
    std::array<char, sizeof(value)> bytes{};
    for (auto& byte : bytes) {
        byte = static_cast<char>(value & 0xff);
        value >>= 8;
    }
    output.write(bytes.data(), bytes.size());
}

std::uint64_t read_size(const unsigned char* bytes) {
    std::uint64_t value = 0;
    for (std::size_t i = 0; i < sizeof(value); ++i) {
        value |= static_cast<std::uint64_t>(bytes[i]) << (8 * i);
    }
    return value;
}

void write_bitmap(const std::string& path, const std::string& chromosome,
                  const std::vector<Position>& retained) {
    const auto byte_count = retained.empty() ? 0 : retained.back() / 8 + 1;
    std::vector<unsigned char> bits;
    if (byte_count > bits.max_size() ||
        byte_count > static_cast<std::uint64_t>(std::numeric_limits<std::streamsize>::max())) {
        throw std::runtime_error("Mask coordinates are too large for a bitmap.");
    }
    bits.resize(static_cast<std::size_t>(byte_count));
    for (const auto start : retained) {
        bits[start / 8] |= static_cast<unsigned char>(1U << (start % 8));
    }

    // The fixed header holds a format version and two little-endian sizes.
    // The chromosome name and one bit per reference position follow it.
    std::ofstream output(path, std::ios::binary);
    output.write(bitmap_magic.data(), bitmap_magic.size());
    write_size(output, chromosome.size());
    write_size(output, byte_count);
    output.write(chromosome.data(), chromosome.size());
    if (!bits.empty()) {
        output.write(reinterpret_cast<const char*>(bits.data()), bits.size());
    }
    output.close();
    if (!output) {
        throw std::runtime_error("Could not write " + path + ".");
    }
}

class ReadOnlyMapping {
public:
    explicit ReadOnlyMapping(const std::string& path) {
        const int file = open(path.c_str(), O_RDONLY);
        if (file < 0) {
            throw std::system_error(errno, std::system_category(), "Could not open " + path);
        }
        struct stat info {};
        if (fstat(file, &info) != 0) {
            const int error = errno;
            close(file);
            throw std::system_error(error, std::system_category(), "Could not stat " + path);
        }
        if (!S_ISREG(info.st_mode) || info.st_size < 0 ||
            static_cast<std::uintmax_t>(info.st_size) >
                std::numeric_limits<std::size_t>::max() ||
            static_cast<std::uintmax_t>(info.st_size) < bitmap_header_size) {
            close(file);
            throw std::runtime_error("Invalid bitmap file size in " + path + ".");
        }
        size = static_cast<std::size_t>(info.st_size);
        const auto mapping = mmap(nullptr, size, PROT_READ, MAP_SHARED, file, 0);
        const int error = errno;
        close(file);
        if (mapping == MAP_FAILED) {
            throw std::system_error(error, std::system_category(), "Could not map " + path);
        }
        data = static_cast<const unsigned char*>(mapping);
    }

    ReadOnlyMapping(const ReadOnlyMapping&) = delete;
    ReadOnlyMapping& operator=(const ReadOnlyMapping&) = delete;

    ~ReadOnlyMapping() {
        munmap(const_cast<unsigned char*>(data), size);
    }

    const unsigned char* data;
    std::size_t size;
};

void select(const std::string& chromosome, Depth threshold, const std::string& list,
            const std::string& output_path, const std::optional<std::string>& bitmap_path,
            std::size_t threads) {
    const auto paths = combined_paths(list);
    const auto workers = std::min(threads, paths.size());
    const auto sites = select_sites(paths, chromosome, threshold, workers);
    std::vector<Position> retained;
    for (const auto& [start, summary] : sites) {
        if (summary.passes(paths.size(), threshold)) {
            retained.push_back(start);
        }
    }
    std::sort(retained.begin(), retained.end());

    std::ofstream output(output_path);
    output << "#chromosome=" << chromosome << '\n';
    output << "#chrom\tstart\tend\n";
    for (const auto start : retained) {
        output << chromosome << '\t' << start << '\t' << start + 1 << '\n';
    }
    output.close();
    if (!output) {
        throw std::runtime_error("Could not write " + output_path + ".");
    }
    if (bitmap_path) {
        write_bitmap(*bitmap_path, chromosome, retained);
    }
    std::cerr << "Retained " << retained.size() << " CpGs on " << chromosome << " across "
              << paths.size() << " donors at median depth >= " << threshold
              << " with " << workers << " selector thread(s).\n";
}

template <typename Keep>
void filter_bed(const std::string& chromosome, const std::string& bed, Keep keep) {
    scan_bed(bed, chromosome, true, &std::cout, [&](Position start, Depth, const std::string& line) {
        if (keep(start)) {
            std::cout << line << '\n';
        }
    });
    if (!std::cout) {
        throw std::runtime_error("Could not write filtered BED rows.");
    }
}

void filter(const std::string& chromosome, const std::string& mask, const std::string& bed) {
    std::vector<Position> positions;
    scan_bed(mask, chromosome, false, nullptr, [&](Position start, Depth, const std::string&) {
        positions.push_back(start);
    });
    auto current = positions.begin();
    filter_bed(chromosome, bed, [&](Position start) {
        while (current != positions.end() && *current < start) {
            ++current;
        }
        return current != positions.end() && *current == start;
    });
}

void filter_bitmap(const std::string& chromosome, const std::string& mask, const std::string& bed) {
    const ReadOnlyMapping bitmap(mask);
    const auto name_size = read_size(bitmap.data + bitmap_magic.size());
    const auto byte_count = read_size(bitmap.data + bitmap_magic.size() + sizeof(name_size));
    const auto payload_size = bitmap.size - bitmap_header_size;
    if (!std::equal(bitmap_magic.begin(), bitmap_magic.end(), bitmap.data) ||
        name_size > payload_size || byte_count != payload_size - name_size) {
        throw std::runtime_error("Invalid bitmap header or file size in " + mask + ".");
    }
    const auto* name = reinterpret_cast<const char*>(bitmap.data + bitmap_header_size);
    if (std::string_view(name, static_cast<std::size_t>(name_size)) != chromosome) {
        throw std::runtime_error("Bitmap " + mask + " does not describe " + chromosome + ".");
    }
    const auto* bits = bitmap.data + bitmap_header_size + name_size;
    filter_bed(chromosome, bed, [&](Position start) {
        const auto byte_index = start / 8;
        return byte_index < byte_count && (bits[byte_index] & (1U << (start % 8))) != 0;
    });
}

void run(int argc, char** argv) {
    if (argc < 2) {
        throw std::runtime_error("Expected select or filter.");
    }
    const std::string mode = argv[1];
    std::unordered_map<std::string, std::string> arguments;
    for (int i = 2; i < argc; i += 2) {
        if (i + 1 == argc || !arguments.emplace(argv[i], argv[i + 1]).second) {
            throw std::runtime_error("Expected a value for each distinct option.");
        }
    }
    const auto optional = [&](const char* name) -> std::optional<std::string> {
        const auto position = arguments.find(name);
        if (position == arguments.end()) {
            return std::nullopt;
        }
        if (position->second.empty()) {
            throw std::runtime_error("Missing value for " + std::string(name) + ".");
        }
        auto value = std::move(position->second);
        arguments.erase(position);
        return value;
    };
    const auto option = [&](const char* name) {
        auto value = optional(name);
        if (!value) {
            throw std::runtime_error("Missing required option " + std::string(name) + ".");
        }
        return std::move(*value);
    };
    const auto chromosome = option("--chromosome");
    if (chromosome.find_first_of("\t\r\n") != std::string::npos || chromosome.front() == '#') {
        throw std::runtime_error("Invalid chromosome name.");
    }
    if (mode == "select") {
        const auto threshold = parse_unsigned<Depth>(option("--min-median-depth"));
        const auto list = option("--combined-list");
        const auto output = option("--output");
        const auto bitmap = optional("--bitmap-output");
        const auto requested_threads = optional("--threads");
        const auto threads = requested_threads ? parse_unsigned<std::size_t>(*requested_threads) : 1;
        if (!arguments.empty() || threshold == 0 || threads == 0) {
            throw std::runtime_error("Select requires a positive median depth, positive thread count and known options.");
        }
        if (bitmap && *bitmap == output) {
            throw std::runtime_error("The text and bitmap mask outputs must be distinct.");
        }
        select(chromosome, threshold, list, output, bitmap, threads);
    } else if (mode == "filter") {
        const auto mask = optional("--mask");
        const auto bitmap = optional("--bitmap-mask");
        const auto bed = option("--bed");
        if (!arguments.empty()) {
            throw std::runtime_error("Unknown filter option " + arguments.begin()->first + ".");
        }
        if (mask.has_value() == bitmap.has_value()) {
            throw std::runtime_error("Filter requires exactly one of --mask and --bitmap-mask.");
        }
        if (bitmap) {
            filter_bitmap(chromosome, *bitmap, bed);
        } else {
            filter(chromosome, *mask, bed);
        }
    } else {
        throw std::runtime_error("Expected select or filter.");
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::ios::sync_with_stdio(false);
        run(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}
