#include <zlib.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

namespace fs = std::filesystem;
using Integer = std::uint32_t;
constexpr std::size_t fan_in = 64;
constexpr std::size_t buffer_size = 64 * 1024;

template <typename Number>
Number unsigned_integer(std::string_view field) {
    Number value = 0;
    const auto end = field.data() + field.size();
    const auto result = std::from_chars(field.data(), end, value);
    if (result.ec != std::errc() || result.ptr != end) {
        throw std::runtime_error("Expected a nonnegative integer.");
    }
    return value;
}

void split(std::string_view line, char separator, std::vector<std::string_view>& fields) {
    fields.clear();
    while (true) {
        const auto end = line.find(separator);
        fields.push_back(line.substr(0, end));
        if (end == std::string_view::npos) {
            return;
        }
        line.remove_prefix(end + 1);
    }
}

class Gzip {
public:
    Gzip(const fs::path& path, const char* mode)
        : path_(path.string()), file_(gzopen(path_.c_str(), mode)) {
        if (!file_) {
            throw std::runtime_error("Could not open " + path_ + ".");
        }
        if (gzbuffer(file_, buffer_size) != 0) {
            gzclose(file_);
            throw std::runtime_error("Could not configure gzip buffering for " + path_ + ".");
        }
    }

    Gzip(const Gzip&) = delete;
    Gzip& operator=(const Gzip&) = delete;
    ~Gzip() {
        if (file_) {
            gzclose(file_);
        }
    }

    void require_compressed() {
        if (fs::file_size(path_) == 0 || gzdirect(file_)) {
            throw std::runtime_error("Expected a gzip-compressed BED slice in " + path_ + ".");
        }
    }

    std::size_t read(void* destination, unsigned int bytes) {
        const int count = gzread(file_, destination, bytes);
        if (count < static_cast<int>(bytes)) {
            int status = Z_OK;
            const char* detail = gzerror(file_, &status);
            if (count < 0 || (status != Z_OK && status != Z_STREAM_END)) {
                throw std::runtime_error("Could not read " + path_ + ": " + detail);
            }
        }
        if (count == 0) {
            finish();
        }
        return static_cast<std::size_t>(count);
    }

    void write(const void* data, unsigned int bytes) {
        if (gzwrite(file_, data, bytes) != static_cast<int>(bytes)) {
            throw std::runtime_error("Could not write " + path_ + ".");
        }
    }

    void finish() {
        const int result = gzclose(file_);
        file_ = nullptr;
        if (result != Z_OK) {
            throw std::runtime_error("Could not finish " + path_ + ".");
        }
    }

private:
    std::string path_;
    gzFile file_;
};

struct Record {
    Integer begin;
    Integer depth;
    double methylation;
};
static_assert(sizeof(Record) == 16);

class BedRecords {
public:
    BedRecords(const fs::path& path, const std::string& chromosome)
        : path_(path.string()), chromosome_(chromosome), input_(path, "rb") {
        input_.require_compressed();
    }

    bool next(Record& record) {
        while (next_line()) {
            constexpr std::string_view pileup_mode = "##pileup-mode=";
            if (line_.compare(0, pileup_mode.size(), pileup_mode) == 0 && line_ != "##pileup-mode=model") {
                fail("Expected model-mode combined CpG calls.");
            }
            if (line_.compare(0, 7, "#chrom\t") == 0) {
                parse_header();
                continue;
            }
            if (line_.empty() || line_.front() == '#') {
                continue;
            }
            split(line_, '\t', fields_);
            if (!width_) {
                // pb-CpG-tools v2 model mode has nine fixed columns and no header.
                width_ = 9;
                begin_ = 1;
                end_ = 2;
                methylation_ = 3;
                type_ = 4;
                depth_ = 5;
                legacy_ = true;
            }
            if (fields_.size() != width_ || fields_.front() != chromosome_) {
                if (legacy_ && fields_.size() != width_) {
                    fail("Expected nine columns in a headerless model-mode BED.");
                }
                fail("Expected a complete CpG row for " + chromosome_ + ".");
            }
            if (type_ && fields_[*type_] != "combined" && fields_[*type_] != "Combined" &&
                fields_[*type_] != "total" && fields_[*type_] != "Total") {
                fail("Expected a combined CpG call.");
            }
            Integer begin, end, depth;
            try {
                begin = unsigned_integer<Integer>(fields_[begin_]);
                end = unsigned_integer<Integer>(fields_[end_]);
                depth = unsigned_integer<Integer>(fields_[depth_]);
            } catch (const std::runtime_error& error) {
                fail(error.what());
            }
            if (end <= begin || end - begin != 1 || (previous_ && begin <= *previous_)) {
                fail("Expected sorted, unique one-base CpG positions.");
            }
            previous_ = begin;
            const auto score = percent(fields_[methylation_]);
            if (legacy_) {
                validate_legacy_scores(depth);
            }
            if (depth > 0) {
                record = {begin, depth, score};
                return true;
            }
        }
        // A valid Tabix query on a headerless BED can return no rows.
        return false;
    }

private:
    [[noreturn]] void fail(const std::string& message) const {
        throw std::runtime_error(path_ + ", line " + std::to_string(line_number_) + ": " + message);
    }

    double percent(std::string_view field) const {
        char* parsed_end = nullptr;
        const double value = std::strtod(field.data(), &parsed_end);
        if (field.empty() || parsed_end != field.data() + field.size() ||
            !std::isfinite(value) || value < 0 || value > 100) {
            fail("Expected a finite methylation score from 0 to 100.");
        }
        return value;
    }

    void validate_legacy_scores(Integer depth) const {
        Integer modified, unmodified;
        try {
            modified = unsigned_integer<Integer>(fields_[6]);
            unmodified = unsigned_integer<Integer>(fields_[7]);
        } catch (const std::runtime_error& error) {
            fail(error.what());
        }
        if (modified > depth || unmodified != depth - modified) {
            fail("Expected the estimated modified and unmodified counts to sum to coverage.");
        }
        percent(fields_[8]);
    }

    bool next_line() {
        line_.clear();
        while (true) {
            if (cursor_ == length_) {
                length_ = input_.read(buffer_.data(), buffer_.size());
                cursor_ = 0;
                if (!length_) {
                    if (line_.empty()) {
                        return false;
                    }
                    break;
                }
            }
            const auto first = buffer_.data() + cursor_;
            const auto last = buffer_.data() + length_;
            const auto newline = std::find(first, last, '\n');
            line_.append(first, newline);
            cursor_ = static_cast<std::size_t>(newline - buffer_.data());
            if (newline != last) {
                ++cursor_;
                break;
            }
        }
        ++line_number_;
        if (!line_.empty() && line_.back() == '\r') {
            line_.pop_back();
        }
        if (line_.find('\0') != std::string::npos) {
            fail("A BED row contains a NUL character.");
        }
        return true;
    }

    void parse_header() {
        if (width_) {
            fail("A second BED header was found.");
        }
        split(line_, '\t', fields_);
        std::unordered_set<std::string_view> unique(fields_.begin(), fields_.end());
        if (unique.size() != fields_.size()) {
            fail("Duplicate BED column name.");
        }
        auto required = [&](std::string_view name, std::string_view alternate = {}) {
            const auto found = std::find_if(fields_.begin(), fields_.end(), [&](const auto field) {
                return field == name || (!alternate.empty() && field == alternate);
            });
            if (found == fields_.end()) {
                fail("Missing BED column " + std::string(name) + ".");
            }
            return static_cast<std::size_t>(found - fields_.begin());
        };
        begin_ = required("begin", "start");
        end_ = required("end");
        depth_ = required("cov", "coverage");
        methylation_ = required("mod_score");
        const auto type = std::find(fields_.begin(), fields_.end(), "type");
        if (type != fields_.end()) {
            type_ = static_cast<std::size_t>(type - fields_.begin());
        }
        width_ = fields_.size();
    }

    std::string path_;
    const std::string& chromosome_;
    Gzip input_;
    std::array<char, buffer_size> buffer_;
    std::string line_;
    std::vector<std::string_view> fields_;
    std::optional<Integer> previous_;
    std::optional<std::size_t> type_;
    bool legacy_ = false;
    std::size_t cursor_ = 0, length_ = 0, line_number_ = 0, width_ = 0;
    std::size_t begin_ = 0, end_ = 0, depth_ = 0, methylation_ = 0;
};

class BinaryRecords {
public:
    BinaryRecords(const fs::path& path, const std::string&) : input_(path, "rb") {}

    bool next(Record& record) {
        if (cursor_ == length_) {
            const auto bytes = input_.read(buffer_.data(), sizeof(buffer_));
            if (!bytes) {
                return false;
            }
            if (bytes % sizeof(Record)) {
                throw std::runtime_error("A temporary merge run was truncated.");
            }
            cursor_ = 0;
            length_ = bytes / sizeof(Record);
        }
        record = buffer_[cursor_++];
        return true;
    }

private:
    Gzip input_;
    std::array<Record, buffer_size / sizeof(Record)> buffer_;
    std::size_t cursor_ = 0, length_ = 0;
};

using Paths = std::vector<fs::path>;

template <typename Source, typename Visit>
void merge_records(const Paths& paths, const std::string& chromosome, Visit visit) {
    struct Entry {
        Record record;
        std::size_t source;
    };
    auto greater = [](const Entry& left, const Entry& right) {
        if (left.record.begin != right.record.begin) {
            return left.record.begin > right.record.begin;
        }
        return left.source > right.source;
    };
    std::vector<std::unique_ptr<Source>> sources;
    std::priority_queue<Entry, std::vector<Entry>, decltype(greater)> queue(greater);
    for (const auto& path : paths) {
        auto input = std::make_unique<Source>(path, chromosome);
        Record record{};
        if (input->next(record)) {
            queue.push({record, sources.size()});
        }
        sources.push_back(std::move(input));
    }
    while (!queue.empty()) {
        auto entry = queue.top();
        queue.pop();
        visit(entry.record);
        if (sources[entry.source]->next(entry.record)) {
            queue.push(entry);
        }
    }
}

template <typename Source>
Paths write_merge_runs(const Paths& inputs, const std::string& chromosome,
                       const fs::path& scratch, std::size_t pass, bool consume) {
    Paths runs;
    for (std::size_t start = 0; start < inputs.size(); start += fan_in) {
        const auto end = std::min(start + fan_in, inputs.size());
        const Paths group(inputs.begin() + start, inputs.begin() + end);
        const auto path = scratch / ("run-" + std::to_string(pass) + "-" + std::to_string(runs.size()) + ".gz");
        Gzip output(path, "wb1");
        std::array<Record, buffer_size / sizeof(Record)> buffer;
        std::size_t size = 0;
        merge_records<Source>(group, chromosome, [&](const Record& record) {
            buffer[size++] = record;
            if (size == buffer.size()) {
                output.write(buffer.data(), sizeof(buffer));
                size = 0;
            }
        });
        if (size > 0) {
            output.write(buffer.data(), static_cast<unsigned int>(size * sizeof(Record)));
        }
        output.finish();
        runs.push_back(path);
        if (consume) {
            for (const auto& old_path : group) {
                fs::remove(old_path);
            }
        }
    }
    return runs;
}

// Type 7 quantiles linearly interpolate at fractional rank (n - 1) * p.
// Optional leading zeros represent absent calls without allocating extra values.
template <typename Number>
double quantile(std::vector<Number>& values, double p, std::size_t zeros = 0) {
    const double rank = static_cast<double>(values.size() + zeros - 1) * p;
    const auto lower_rank = static_cast<std::size_t>(rank);
    const double weight = rank - lower_rank;
    if (lower_rank < zeros) {
        return weight > 0 && lower_rank + 1 == zeros
            ? weight * *std::min_element(values.begin(), values.end())
            : 0;
    }
    auto lower = values.begin() + (lower_rank - zeros);
    std::nth_element(values.begin(), lower, values.end());
    if (weight == 0) {
        return *lower;
    }
    const auto upper = std::min_element(lower + 1, values.end());
    return (1 - weight) * *lower + weight * *upper;
}

template <typename Number>
void write_array(std::ostream& output, const std::vector<Number>& values, std::size_t first = 0) {
    output << '[';
    for (std::size_t index = first; index < values.size(); ++index) {
        if (index > first) {
            output << ',';
        }
        output << values[index];
    }
    output << ']';
}

class SiteStatistics {
public:
    SiteStatistics(const std::string& chromosome, std::size_t donors,
                   const std::vector<Integer>& cutoffs, Integer methylation_min_reads, Gzip& output)
        : chromosome_(chromosome), donors_(donors), cutoffs_(cutoffs),
          methylation_min_reads_(methylation_min_reads), output_(output), bins_(cutoffs.size() + 1) {
        depths_.reserve(donors);
        methylation_.reserve(donors);
    }

    void add(const Record& record) {
        if (!depths_.empty() && record.begin != begin_) {
            flush();
        }
        begin_ = record.begin;
        depths_.push_back(record.depth);
        depth_sum_ += record.depth;
        const auto bin = std::upper_bound(cutoffs_.begin(), cutoffs_.end(), record.depth);
        ++bins_[bin - cutoffs_.begin()];
        if (record.depth >= methylation_min_reads_) {
            methylation_.push_back(record.methylation);
            const double delta = record.methylation - methylation_mean_;
            methylation_mean_ += delta / methylation_.size();
            methylation_m2_ += delta * (record.methylation - methylation_mean_);
        }
    }

    std::size_t finish() {
        if (!depths_.empty()) {
            flush();
        }
        return sites_;
    }

private:
    void flush() {
        for (std::size_t index = bins_.size() - 1; index > 1; --index) {
            bins_[index - 1] += bins_[index];
        }
        std::ostringstream line;
        line << std::setprecision(std::numeric_limits<double>::max_digits10)
             << "{\"chrom\":\"" << chromosome_ << "\",\"begin\":" << begin_
             << ",\"end\":" << begin_ + 1 << ",\"donors_emitted\":" << depths_.size()
             << ",\"donors_by_min_reads\":";
        write_array(line, bins_, 1);
        line << ",\"mean_depth_observed\":" << static_cast<double>(depth_sum_) / depths_.size()
             << ",\"median_depth_observed\":" << quantile(depths_, 0.5)
             << ",\"p10_depth_observed\":" << quantile(depths_, 0.1)
             << ",\"p90_depth_observed\":" << quantile(depths_, 0.9)
             << ",\"mean_depth_all\":" << static_cast<double>(depth_sum_) / donors_
             << ",\"median_depth_all\":" << quantile(depths_, 0.5, donors_ - depths_.size())
             << ",\"methylation_donors\":" << methylation_.size();
        if (methylation_.empty()) {
            line << ",\"mean_methylation_pct\":null,\"median_methylation_pct\":null"
                    ",\"sd_methylation_pct\":null,\"mad_methylation_pct\":null";
        } else {
            const double median = quantile(methylation_, 0.5);
            line << ",\"mean_methylation_pct\":" << methylation_mean_
                 << ",\"median_methylation_pct\":" << median << ",\"sd_methylation_pct\":";
            if (methylation_.size() > 1) {
                line << std::sqrt(methylation_m2_ / (methylation_.size() - 1));
            } else {
                line << "null";
            }
            for (auto& value : methylation_) {
                value = std::abs(value - median);
            }
            line << ",\"mad_methylation_pct\":" << quantile(methylation_, 0.5);
        }
        line << "}\n";
        const auto result = line.str();
        output_.write(result.data(), static_cast<unsigned int>(result.size()));
        ++sites_;
        depths_.clear();
        methylation_.clear();
        std::fill(bins_.begin(), bins_.end(), 0);
        depth_sum_ = 0;
        methylation_mean_ = methylation_m2_ = 0;
    }

    const std::string& chromosome_;
    std::size_t donors_;
    const std::vector<Integer>& cutoffs_;
    Integer methylation_min_reads_;
    Gzip& output_;
    std::vector<std::size_t> bins_;
    std::vector<Integer> depths_;
    std::vector<double> methylation_;
    std::size_t sites_ = 0;
    Integer begin_ = 0;
    std::uint64_t depth_sum_ = 0;
    double methylation_mean_ = 0, methylation_m2_ = 0;
};

class Scratch {
public:
    explicit Scratch(const fs::path& parent) {
        auto pattern = (parent / ".cpg-reduce-XXXXXX").string();
        const auto temporary = mkdtemp(pattern.data());
        if (!temporary) {
            throw std::runtime_error("Could not create a task-local temporary directory.");
        }
        path = temporary;
    }

    Scratch(const Scratch&) = delete;
    Scratch& operator=(const Scratch&) = delete;
    ~Scratch() {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }

    fs::path path;
};

Paths read_paths(const fs::path& path) {
    std::ifstream input(path);
    Paths files;
    std::unordered_set<std::string> seen;
    for (std::string line; std::getline(input, line);) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line.find('\0') != std::string::npos || line.find("://") != std::string::npos) {
            throw std::runtime_error("Expected local paths in the chromosome slice list.");
        }
        auto canonical = fs::canonical(line);
        if (!fs::is_regular_file(canonical) || !seen.insert(canonical.string()).second) {
            throw std::runtime_error("Expected one distinct local BED slice per donor.");
        }
        files.push_back(std::move(canonical));
    }
    if (!input.eof() || files.empty()) {
        throw std::runtime_error("Expected at least one readable donor slice in " + path.string() + ".");
    }
    return files;
}

void reduce(const Paths& paths, const std::string& chromosome, const std::vector<Integer>& cutoffs,
            Integer methylation_min_reads, const fs::path& output) {
    if (fs::exists(output) && (!fs::is_directory(output) || !fs::is_empty(output))) {
        throw std::runtime_error("The output directory must be absent or empty.");
    }
    fs::create_directories(output.parent_path());
    const Scratch scratch(output.parent_path());
    const auto pending = scratch.path / "outputs";
    fs::create_directory(pending);
    Gzip results(pending / (chromosome + ".cpg_stats.jsonl.gz"), "wb1");
    SiteStatistics statistics(chromosome, paths.size(), cutoffs, methylation_min_reads, results);
    auto observe = [&](const Record& row) { statistics.add(row); };
    if (paths.size() <= fan_in) {
        merge_records<BedRecords>(paths, chromosome, observe);
    } else {
        std::size_t pass = 1;
        auto runs = write_merge_runs<BedRecords>(paths, chromosome, scratch.path, pass, false);
        while (runs.size() > fan_in) {
            runs = write_merge_runs<BinaryRecords>(runs, chromosome, scratch.path, ++pass, true);
        }
        merge_records<BinaryRecords>(runs, chromosome, observe);
    }
    const auto sites = statistics.finish();
    results.finish();
    std::ofstream metadata(pending / (chromosome + ".cpg_stats_metadata.json"));
    metadata << "{\"schema_version\":1,\"chromosome\":\"" << chromosome
             << "\",\"donors\":" << paths.size() << ",\"sites\":" << sites << ",\"read_cutoffs\":";
    write_array(metadata, cutoffs);
    metadata << ",\"methylation_min_reads\":" << methylation_min_reads << "}\n";
    metadata.close();
    if (!metadata) {
        throw std::runtime_error("Could not write statistics metadata.");
    }
    fs::rename(pending, output);
    std::cout << "Chromosome " << chromosome << " has " << sites << " observed CpGs in "
              << paths.size() << " donor inputs.\n";
}

constexpr std::string_view usage =
    "cpg_statistics_reduce --slices-list PATH --chromosome NAME --read-cutoffs 4,8 "
    "--methylation-min-reads N --output-dir PATH";

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage << '\n';
        return 0;
    }
    try {
        if (argc != 11) {
            throw std::runtime_error(std::string(usage));
        }
        std::unordered_map<std::string, std::string> flags;
        for (int index = 1; index < argc; index += 2) {
            if (!flags.emplace(argv[index], argv[index + 1]).second) {
                throw std::runtime_error("Duplicate argument " + std::string(argv[index]) + ".");
            }
        }
        for (const auto name : {"--slices-list", "--chromosome", "--read-cutoffs", "--methylation-min-reads", "--output-dir"}) {
            if (!flags.count(name) || flags.at(name).empty()) {
                throw std::runtime_error("Missing argument " + std::string(name) + ".");
            }
        }
        const auto alphanumeric = [](char value) {
            return (value >= 'A' && value <= 'Z') || (value >= 'a' && value <= 'z') ||
                   (value >= '0' && value <= '9');
        };
        const auto& chromosome = flags.at("--chromosome");
        if (!alphanumeric(chromosome.front()) || !std::all_of(chromosome.begin(), chromosome.end(), [&](char value) {
                return alphanumeric(value) || value == '.' || value == '_' || value == '-';
            })) {
            throw std::runtime_error("Invalid chromosome name.");
        }
        const auto methylation_min_reads = unsigned_integer<Integer>(flags.at("--methylation-min-reads"));
        std::vector<std::string_view> fields;
        split(flags.at("--read-cutoffs"), ',', fields);
        std::vector<Integer> cutoffs;
        for (const auto field : fields) {
            const auto cutoff = unsigned_integer<Integer>(field);
            if (cutoff == 0 || (!cutoffs.empty() && cutoff <= cutoffs.back())) {
                throw std::runtime_error("Read cutoffs must be positive and strictly increasing.");
            }
            cutoffs.push_back(cutoff);
        }
        if (methylation_min_reads == 0) {
            throw std::runtime_error("The methylation read cutoff must be positive.");
        }
        reduce(read_paths(flags.at("--slices-list")), chromosome, cutoffs, methylation_min_reads,
               fs::absolute(flags.at("--output-dir")).lexically_normal());
    } catch (const std::exception& error) {
        std::cerr << "CpG statistics error: " << error.what() << '\n';
        return 1;
    }
}
