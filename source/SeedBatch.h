#ifndef STAR_SEED_BATCH_H
#define STAR_SEED_BATCH_H
#include <memory>
#include <vector>
#include <cstddef>
class Parameters;
class Genome;
struct PreparedRead;
struct StitchBatch;
struct StitchResults;
struct ClipBatch;

class SeedBatchExecutor {
public:
    SeedBatchExecutor(Parameters& parameters, Genome& genome);
    ~SeedBatchExecutor();
    void run(std::vector<PreparedRead>& reads, unsigned worker);
    std::size_t project(std::vector<PreparedRead>& reads,unsigned worker,std::size_t first);
    void report();
    bool stitchEnabled() const;
    // Device setup runs in the background. False while it is still running; workers map
    // with the original CPU path until then. Rethrows a setup failure in required mode.
    bool deviceSettled() const;
    void stitch(const StitchBatch& batch, StitchResults& results, unsigned slot);
    bool clip(const ClipBatch& batch, unsigned worker);
private:
    void barcodeSubmit(const std::vector<PreparedRead>& reads, unsigned worker);
    void barcodeCollect(std::vector<PreparedRead>& reads, unsigned worker);
    struct State;
    std::unique_ptr<State> state;
};
#endif
