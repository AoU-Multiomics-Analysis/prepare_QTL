#include <zlib.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using Count = std::uint64_t;

Count unsigned_integer(std::string_view value) {
    Count parsed = 0;
    const auto* end = value.data() + value.size();
    const auto result = std::from_chars(value.data(), end, parsed);
    if (result.ec != std::errc() || result.ptr != end) {
        throw std::runtime_error("Expected a nonnegative integer: " + std::string(value));
    }
    return parsed;
}

Count add(Count left, Count right) {
    if (right > std::numeric_limits<Count>::max() - left) {
        throw std::runtime_error("Read counts exceed the supported range.");
    }
    return left + right;
}

void split_fields(const std::string& line, std::vector<std::string_view>& fields) {
    fields.clear();
    std::string_view remainder(line);
    for (;;) {
        const auto delimiter = remainder.find('\t');
        fields.push_back(remainder.substr(0, delimiter));
        if (delimiter == std::string_view::npos) {
            return;
        }
        remainder.remove_prefix(delimiter + 1);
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
    throw std::runtime_error("Missing column " + std::string(*names.begin()) + ".");
}

// zlib reads plain text, gzip and BGZF transparently.
class LineReader {
public:
    explicit LineReader(std::string path) : path_(std::move(path)), handle_(gzopen(path_.c_str(), "rb")) {
        if (handle_ == nullptr) {
            throw std::runtime_error("Cannot open " + path_ + ".");
        }
        if (gzbuffer(handle_, 1 << 20) != 0) {
            gzclose(handle_);
            throw std::runtime_error("Cannot allocate input buffer for " + path_ + ".");
        }
    }

    LineReader(const LineReader&) = delete;
    LineReader& operator=(const LineReader&) = delete;

    ~LineReader() {
        gzclose(handle_);
    }

    bool next(std::string& line) {
        line.clear();
        while (gzgets(handle_, buffer_.data(), static_cast<int>(buffer_.size())) != nullptr) {
            line.append(buffer_.data());
            if (!line.empty() && line.back() == '\n') {
                line.pop_back();
                if (!line.empty() && line.back() == '\r') {
                    line.pop_back();
                }
                ++line_number_;
                return true;
            }
        }
        int error = Z_OK;
        const char* detail = gzerror(handle_, &error);
        if (error != Z_OK && error != Z_STREAM_END) {
            throw std::runtime_error("Cannot read " + path_ + ": " + detail);
        }
        if (!line.empty()) {
            ++line_number_;
            return true;
        }
        return false;
    }

    std::string location() const {
        return path_ + ", line " + std::to_string(line_number_);
    }

private:
    std::string path_;
    gzFile handle_;
    std::array<char, 8192> buffer_{};
    std::size_t line_number_ = 0;
};

struct Site {
    Count start;
    Count methylated;
    Count unmethylated;

    Count depth() const {
        return methylated + unmethylated;
    }
};

class BedReader {
public:
    explicit BedReader(const std::string& path) : source_(path) {}

    void advance() {
        while (source_.next(line_)) {
            if (line_.empty() || line_.compare(0, 2, "##") == 0) {
                continue;
            }
            try {
                if (line_.front() == '#') {
                    if (line_.compare(0, 7, "#chrom\t") == 0) {
                        parse_header();
                    }
                    continue;
                }
                if (!has_header_) {
                    throw std::runtime_error("Expected the pb-CpG-tools BED header before observations.");
                }
                split_fields(line_, fields_);
                const auto start = unsigned_integer(fields_.at(columns_[1]));
                const auto end = unsigned_integer(fields_.at(columns_[2]));
                const auto coverage = unsigned_integer(fields_.at(columns_[3]));
                const auto methylated = unsigned_integer(fields_.at(columns_[4]));
                const auto unmethylated = unsigned_integer(fields_.at(columns_[5]));
                if (fields_.at(columns_[0]) != chromosome_ || (previous_ && start <= current_.start) ||
                    end <= start || end - start != 1 || methylated > coverage ||
                    unmethylated != coverage - methylated) {
                    throw std::runtime_error("Expected a sorted single-chromosome CpG BED with consistent read counts.");
                }
                current_ = {start, methylated, unmethylated};
                previous_ = true;
                valid_ = true;
                return;
            } catch (const std::exception& error) {
                throw std::runtime_error(source_.location() + ": " + error.what());
            }
        }
        valid_ = false;
    }

    void initialize(const std::string& chromosome) {
        chromosome_ = chromosome;
        advance();
    }

    void advance_to(Count position) {
        while (valid_ && current_.start < position) {
            advance();
        }
    }

    bool before(Count end) const {
        return valid_ && current_.start < end;
    }

    Site current() const {
        return current_;
    }

private:
    void parse_header() {
        split_fields(line_, fields_);
        const std::array<std::size_t, 6> parsed = {
            column(fields_, {"#chrom"}),
            column(fields_, {"begin", "start"}),
            column(fields_, {"end"}),
            column(fields_, {"cov", "coverage"}),
            column(fields_, {"est_mod_count", "mod_count"}),
            column(fields_, {"est_unmod_count", "unmod_count"}),
        };
        if (has_header_ && columns_ != parsed) {
            throw std::runtime_error("BED columns changed within the file.");
        }
        columns_ = parsed;
        has_header_ = true;
    }

    LineReader source_;
    std::string chromosome_;
    std::string line_;
    std::vector<std::string_view> fields_;
    std::array<std::size_t, 6> columns_{};
    Site current_{};
    bool has_header_ = false;
    bool previous_ = false;
    bool valid_ = false;
};

class SharedCpgCounts {
public:
    explicit SharedCpgCounts(const std::string& path) : source_(path) {
        if (!source_.next(line_) || line_ != "region_id\tn_shared_cpgs") {
            throw std::runtime_error(source_.location() + ": Expected region_id and n_shared_cpgs columns.");
        }
    }

    Count read(std::string_view region, Count region_length) {
        if (!source_.next(line_)) {
            throw std::runtime_error(source_.location() + ": Shared CpG file is missing a count for region "
                                     + std::string(region) + ".");
        }
        const std::string_view row(line_);
        const auto separator = row.find('\t');
        if (separator == std::string_view::npos || row.substr(0, separator) != region) {
            throw std::runtime_error(source_.location() + ": Shared CpG file expected region "
                                     + std::string(region) + ".");
        }
        const auto count = unsigned_integer(row.substr(separator + 1));
        if (count > region_length) {
            throw std::runtime_error(source_.location() + ": The shared CpG count exceeds the region length.");
        }
        return count;
    }

    void check_end() {
        if (source_.next(line_)) {
            throw std::runtime_error(source_.location() + ": Shared CpG file has extra rows.");
        }
    }

private:
    LineReader source_;
    std::string line_;
};

struct Counts {
    Count methylated = 0;
    Count unmethylated = 0;
    Count cpgs = 0;

    void observe(Site site) {
        methylated = add(methylated, site.methylated);
        unmethylated = add(unmethylated, site.unmethylated);
        ++cpgs;
    }

    long double weighted_percentage(bool smoothed) const {
        const long double prior = smoothed ? cpgs : 0;
        return 100 * (methylated + prior) / (static_cast<long double>(methylated) + unmethylated + 2 * prior);
    }
};

long double median(std::vector<Count>& depths) {
    const auto middle = depths.begin() + depths.size() / 2;
    std::nth_element(depths.begin(), middle, depths.end());
    if (depths.size() % 2) {
        return *middle;
    }
    return (static_cast<long double>(*middle) + *std::max_element(depths.begin(), middle)) / 2;
}

long double log_choose(Count n, Count k) {
    return std::lgamma(static_cast<long double>(n) + 1)
        - std::lgamma(static_cast<long double>(k) + 1)
        - std::lgamma(static_cast<long double>(n - k) + 1);
}

template <typename Predicate>
Count first_true(Count lower, Count upper, Predicate predicate) {
    while (lower < upper) {
        const auto middle = lower + (upper - lower) / 2;
        if (predicate(middle)) {
            upper = middle;
        } else {
            lower = middle + 1;
        }
    }
    return lower;
}

// The conditional table likelihood is unimodal. This finds the two tails
// with probability at most that of the observed table, then sums them with
// successive hypergeometric probability ratios.
long double fisher_two_sided(const Counts& hap1, const Counts& hap2) {
    const auto row1 = add(hap1.methylated, hap1.unmethylated);
    const auto methylated = add(hap1.methylated, hap2.methylated);
    const auto unmethylated = add(hap1.unmethylated, hap2.unmethylated);
    const auto total = add(methylated, unmethylated);
    const auto lower = row1 > unmethylated ? row1 - unmethylated : 0;
    const auto upper = std::min(row1, methylated);
    if (lower == upper) {
        return 1;
    }
    const auto forward_ratio = [&](Count x) {
        return (static_cast<long double>(methylated - x) / (x + 1))
            * (static_cast<long double>(row1 - x) / (unmethylated - (row1 - x) + 1));
    };
    const auto backward_ratio = [&](Count x) {
        return (static_cast<long double>(x) / (methylated - x + 1))
            * (static_cast<long double>(unmethylated - (row1 - x)) / (row1 - x + 1));
    };
    const auto mode = first_true(lower, upper, [&](Count x) { return forward_ratio(x) <= 1; });
    const auto log_weight = [&](Count x) {
        return log_choose(methylated, x) + log_choose(unmethylated, row1 - x);
    };
    // Use the relative tolerance of R's fisher.test for equal probabilities.
    const auto threshold = log_weight(hap1.methylated) + std::log1p(1e-7L);
    const auto included = [&](Count x) { return log_weight(x) <= threshold; };
    if (included(mode)) {
        return 1;
    }
    const auto normalize = log_choose(total, row1);
    const auto left_end = first_true(lower, mode, [&](Count x) { return !included(x); });
    const auto right_start = first_true(mode, upper, included);
    const auto tail = [&](Count start, Count limit, bool right) {
        long double weight = 1;
        long double sum = 1;
        for (Count x = start; x != limit; x = right ? x + 1 : x - 1) {
            const auto ratio = right ? forward_ratio(x) : backward_ratio(x);
            weight *= ratio;
            sum += weight;
            // Ratios decrease away from the mode. Bound the unprocessed
            // tail by a geometric series before stopping.
            if (weight <= std::numeric_limits<long double>::epsilon() * sum * (1 - ratio)) {
                break;
            }
        }
        return std::exp(log_weight(start) - normalize) * sum;
    };
    long double probability = 0;
    if (left_end != lower) {
        probability += tail(left_end - 1, lower, false);
    }
    if (included(right_start)) {
        probability += tail(right_start, upper, true);
    }
    return std::min(probability, 1.0L);
}

struct Options {
    std::string regions;
    std::string combined;
    std::string hap1;
    std::string hap2;
    Count combined_depth;
    Count haplotype_depth;
    Count min_cpgs;
    std::optional<std::string> shared_cpg_counts;
    Count coverage_percent;
};

Options parse_options(int argc, char** argv) {
    std::unordered_map<std::string, std::string> arguments;
    for (int i = 1; i < argc; i += 2) {
        if (i + 1 == argc || !arguments.emplace(argv[i], argv[i + 1]).second) {
            throw std::runtime_error("Expected a value for each distinct option.");
        }
    }
    const auto optional = [&](const char* name) -> std::optional<std::string> {
        const auto found = arguments.find(name);
        if (found == arguments.end()) {
            return std::nullopt;
        }
        auto value = std::move(found->second);
        arguments.erase(found);
        return value;
    };
    const auto option = [&](const char* name) -> std::string {
        auto value = optional(name);
        if (!value) {
            throw std::runtime_error("Missing required option " + std::string(name) + ".");
        }
        return std::move(*value);
    };
    auto shared_cpg_counts = optional("--shared-cpg-counts");
    const auto coverage_percent = optional("--min-covered-cpg-percent");
    if (coverage_percent && !shared_cpg_counts) {
        throw std::runtime_error("--min-covered-cpg-percent requires --shared-cpg-counts.");
    }
    if (shared_cpg_counts && shared_cpg_counts->compare(0, 5, "gs://") == 0) {
        throw std::runtime_error("Localization error: cannot read " + *shared_cpg_counts + ".");
    }
    const Options options = {
        option("--regions"), option("--combined"), option("--hap1"), option("--hap2"),
        unsigned_integer(option("--min-combined-depth")),
        unsigned_integer(option("--min-haplotype-depth")),
        unsigned_integer(option("--min-cpgs")),
        std::move(shared_cpg_counts),
        coverage_percent ? unsigned_integer(*coverage_percent) : 80,
    };
    if (!arguments.empty()) {
        throw std::runtime_error("Unknown option " + arguments.begin()->first + ".");
    }
    if (options.combined_depth == 0 || options.haplotype_depth == 0 || options.min_cpgs == 0) {
        throw std::runtime_error("Minimum depths and CpG count must be positive.");
    }
    if (options.coverage_percent < 1 || options.coverage_percent > 100) {
        throw std::runtime_error("Minimum covered CpG percent must be between 1 and 100.");
    }
    return options;
}

void print_value(long double value, bool supported) {
    std::cout << '\t';
    if (supported) {
        std::cout << value;
    } else {
        std::cout << "NA";
    }
}

void print_estimates(const Counts& counts, bool supported) {
    print_value(supported ? counts.weighted_percentage(false) : 0, supported);
    print_value(supported ? counts.weighted_percentage(true) : 0, supported);
}

void run(const Options& options) {
    LineReader regions(options.regions);
    BedReader combined(options.combined);
    BedReader hap1(options.hap1);
    BedReader hap2(options.hap2);
    std::optional<SharedCpgCounts> shared_counts;
    if (options.shared_cpg_counts) {
        shared_counts.emplace(*options.shared_cpg_counts);
    }
    std::string line;
    std::vector<std::string_view> fields;
    if (!regions.next(line)) {
        throw std::runtime_error("Region file is empty.");
    }
    split_fields(line, fields);
    const auto chr_column = column(fields, {"chrom"});
    const auto start_column = column(fields, {"start"});
    const auto end_column = column(fields, {"end"});
    const auto id_column = column(fields, {"region_id"});

    std::cout << std::setprecision(17)
              << "region_id\tcombined_weighted_raw_pp\tcombined_weighted_pp\t"
              << "n_combined_cpgs\tcombined_methylated_reads\tcombined_unmethylated_reads\tcombined_median_depth\t"
              << "hap1_weighted_raw_pp\thap1_weighted_pp\thap2_weighted_raw_pp\thap2_weighted_pp\t"
              << "asm_delta_pp\tasm_abs_delta_pp\tn_asm_cpgs\t"
              << "hap1_methylated_reads\thap1_unmethylated_reads\thap2_methylated_reads\thap2_unmethylated_reads\t"
              << "asm_fishers_pvalue";
    if (shared_counts) {
        std::cout << "\tcombined_equal_raw_pp\tcombined_equal_pp\tn_shared_cpgs";
    }
    std::cout << '\n';
    std::string chromosome;
    Count previous_end = 0;
    std::vector<Count> depths;
    while (regions.next(line)) {
        split_fields(line, fields);
        const auto chrom = fields.at(chr_column);
        const auto start = unsigned_integer(fields.at(start_column));
        const auto end = unsigned_integer(fields.at(end_column));
        const auto id = fields.at(id_column);
        if (chrom.empty() || id.empty() || end <= start || start < previous_end ||
            (!chromosome.empty() && chrom != chromosome)) {
            throw std::runtime_error(regions.location() + ": Expected sorted, nonoverlapping regions on one chromosome.");
        }
        if (chromosome.empty()) {
            chromosome = std::string(chrom);
            combined.initialize(chromosome);
            hap1.initialize(chromosome);
            hap2.initialize(chromosome);
        }
        previous_end = end;

        Counts total;
        Counts first;
        Counts second;
        const Count shared_cpgs = shared_counts ? shared_counts->read(id, end - start) : 0;
        long double sum_beta = 0;
        long double sum_smoothed_beta = 0;
        long double sum_asm_difference = 0;
        depths.clear();
        combined.advance_to(start);
        while (combined.before(end)) {
            const auto site = combined.current();
            if (site.depth() >= options.combined_depth) {
                total.observe(site);
                depths.push_back(site.depth());
                if (shared_counts) {
                    const auto depth = static_cast<long double>(site.depth());
                    sum_beta += site.methylated / depth;
                    sum_smoothed_beta += (site.methylated + 1.0L) / (depth + 2);
                }
            }
            combined.advance();
        }
        if (shared_counts && total.cpgs > shared_cpgs) {
            throw std::runtime_error(regions.location() + ": The qualifying CpG count exceeds the shared CpG count.");
        }

        hap1.advance_to(start);
        hap2.advance_to(start);
        while (hap1.before(end) && hap2.before(end)) {
            const auto left = hap1.current();
            const auto right = hap2.current();
            if (left.start < right.start) {
                hap1.advance_to(right.start);
            } else if (right.start < left.start) {
                hap2.advance_to(left.start);
            } else {
                const auto left_depth = left.depth();
                const auto right_depth = right.depth();
                if (left_depth >= options.haplotype_depth && right_depth >= options.haplotype_depth) {
                    first.observe(left);
                    second.observe(right);
                    const auto left_fraction = static_cast<long double>(left.methylated) / left_depth;
                    const auto right_fraction = static_cast<long double>(right.methylated) / right_depth;
                    const auto common_depth = static_cast<long double>(std::min(left_depth, right_depth));
                    // Apply the same +1/+1 pseudocount adjustment to both haplotypes.
                    sum_asm_difference += (right_fraction - left_fraction) * common_depth / (common_depth + 2);
                }
                hap1.advance();
                hap2.advance();
            }
        }

        // Compute ceil(shared_cpgs * coverage_percent / 100) without overflow.
        const Count required_cpgs = shared_cpgs / 100 * options.coverage_percent
            + (shared_cpgs % 100 * options.coverage_percent + 99) / 100;
        const bool combined_supported = total.cpgs >= options.min_cpgs &&
            (!shared_counts || (shared_cpgs > 0 && total.cpgs >= required_cpgs));
        const bool asm_supported = first.cpgs >= options.min_cpgs;
        std::cout << id;
        print_estimates(total, combined_supported);
        std::cout << '\t' << total.cpgs << '\t' << total.methylated << '\t' << total.unmethylated;
        print_value(depths.empty() ? 0 : median(depths), !depths.empty());
        print_estimates(first, asm_supported);
        print_estimates(second, asm_supported);
        const auto delta = asm_supported ? 100 * sum_asm_difference / first.cpgs : 0;
        print_value(delta, asm_supported);
        print_value(std::abs(delta), asm_supported);
        std::cout << '\t' << first.cpgs << '\t' << first.methylated << '\t' << first.unmethylated
                  << '\t' << second.methylated << '\t' << second.unmethylated;
        print_value(asm_supported ? fisher_two_sided(first, second) : 0, asm_supported);
        if (shared_counts) {
            print_value(combined_supported ? 100 * sum_beta / total.cpgs : 0, combined_supported);
            print_value(combined_supported ? 100 * sum_smoothed_beta / total.cpgs : 0, combined_supported);
            std::cout << '\t' << shared_cpgs;
        }
        std::cout << '\n';
    }
    if (chromosome.empty()) {
        throw std::runtime_error("Region file has no fitted intervals.");
    }
    if (shared_counts) {
        shared_counts->check_end();
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--version") {
        std::cout << "methbat_weighted_profile 2\n";
        return 0;
    }
    try {
        std::ios::sync_with_stdio(false);
        run(parse_options(argc, argv));
        if (!std::cout.flush()) {
            throw std::runtime_error("Could not write the weighted region profiles.");
        }
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}
