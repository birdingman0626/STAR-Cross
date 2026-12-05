#ifndef STAR_PHASE_TIMERS_H
#define STAR_PHASE_TIMERS_H
#include <array>
#include <cstddef>
#include <ostream>

// Per-worker wall-time accumulators reported in Log.out. Each enum lists the
// phases in report order; the names are the Log.out keys.
enum class ChunkPhase {read, load, seed, project, collect, stitch, align, write, clip, count};
enum class AlignPhase {map, select, chimeric, output, collectMap, annot, cbumi, soloRecord, otherOutput,
                       stitchPieces, loadRead, loadSave, restore, count};

template<class Phase>
struct PhaseSeconds {
    static constexpr std::size_t size = static_cast<std::size_t>(Phase::count);
    std::array<double, size> seconds{};
    double& operator[](Phase p) {return seconds[static_cast<std::size_t>(p)];}
    double operator[](Phase p) const {return seconds[static_cast<std::size_t>(p)];}
};

inline const char* phaseName(ChunkPhase p) {
    static const char* const names[] = {"read","load","seed","project","collect","stitch","align","write","clip"};
    static_assert(sizeof(names)/sizeof(names[0]) == PhaseSeconds<ChunkPhase>::size, "one name per ChunkPhase");
    return names[static_cast<std::size_t>(p)];
}
inline const char* phaseName(AlignPhase p) {
    static const char* const names[] = {"map","select","chimeric","output","collect_map","annot","cbumi","solo_record",
                                        "other_output","stitch_pieces","load_read","load_save","restore"};
    static_assert(sizeof(names)/sizeof(names[0]) == PhaseSeconds<AlignPhase>::size, "one name per AlignPhase");
    return names[static_cast<std::size_t>(p)];
}

// Writes " key=value" for every phase, in enum order, with the stream's current format.
template<class Phase>
std::ostream& operator<<(std::ostream& out, const PhaseSeconds<Phase>& t) {
    for (std::size_t i = 0; i < PhaseSeconds<Phase>::size; ++i)
        out << ' ' << phaseName(static_cast<Phase>(i)) << '=' << t.seconds[i];
    return out;
}
#endif
