#ifndef STAR_BAM_SORT_BINS_H
#define STAR_BAM_SORT_BINS_H
#include <cstdint>
#include <mutex>
#include <vector>

using sortStart_t = unsigned long long; // STAR uint64; uint64_t is a different type on LP64

// Genomic start of each coordinate-sorting bin. Bin n-1 holds unmapped reads.
// The first mapping worker whose sample has mapped reads chooses the starts;
// the others reuse them. Run state, not configuration: Parameters copies get
// their own undetermined instance.
class SortBinStarts {
public:
    SortBinStarts() = default;
    SortBinStarts(const SortBinStarts& o) : starts_(o.starts_.size()) {}
    SortBinStarts& operator=(const SortBinStarts& o) {
        if (this != &o) reset(static_cast<uint32_t>(o.starts_.size()));
        return *this;
    }

    void reset(uint32_t nBins) {
        std::lock_guard<std::mutex> g(mutex_);
        starts_.assign(nBins, 0);
        determined_ = false;
    }

    // Held while a worker checks determined() and calls choose().
    std::unique_lock<std::mutex> lock() { return std::unique_lock<std::mutex>(mutex_); }
    bool determined() const { return determined_; }

    // Quantiles of one worker's sorted mapped-read starts. An empty sample
    // chooses nothing. Starts are non-decreasing, so equal starts (few reads)
    // leave some bins empty but keep the coordinate order.
    static void quantiles(const sortStart_t* sorted, unsigned long long n, uint32_t nBins, sortStart_t* out) {
        out[0] = 0;
        for (uint32_t ib = 1; ib + 1 < nBins; ib++)
            out[ib] = sorted[n * ib / (nBins - 1)];
    }
    // Call with lock() held. Returns false if there is nothing to choose from.
    bool choose(const sortStart_t* sorted, unsigned long long n) {
        if (determined_ || n == 0 || starts_.size() < 2) return false;
        quantiles(sorted, n, static_cast<uint32_t>(starts_.size()), starts_.data());
        determined_ = true;
        return true;
    }

    // Read without the lock only after this thread saw determined() under it.
    const sortStart_t* data() const { return starts_.data(); }
    uint32_t size() const { return static_cast<uint32_t>(starts_.size()); }

private:
    std::mutex mutex_;
    std::vector<sortStart_t> starts_;
    bool determined_ = false;
};
#endif
