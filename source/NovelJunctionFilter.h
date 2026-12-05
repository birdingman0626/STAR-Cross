#ifndef STAR_NOVEL_JUNCTION_FILTER_H
#define STAR_NOVEL_JUNCTION_FILTER_H
#include "IncludeDefine.h"
#include "binarySearch2.h"
#include <memory>
#include <vector>

// --outFilterType BySJout: the novel junctions that passed the stage-1 filter.
// In stage 2 every stitcher rejects a transcript with a canonical, unannotated
// junction outside this set. Run state, not configuration: Parameters copies
// share one set, as the pass copies share the stage-1 result.
class NovelJunctionFilter {
public:
    // starts and ends of the junctions (first and last intron base), sorted by start
    void assign(std::vector<uint64> starts, std::vector<uint64> ends) {
        data=std::make_shared<const Junctions>(Junctions{std::move(starts),std::move(ends)});
    }
    uint64 size() const {return data ? data->start.size() : 0;}
    bool contains(uint64 start, uint64 end) const {
        if (!data) return false;
        return binarySearch2(start,end,data->start.data(),data->end.data(),(int) data->start.size()) >= 0;
    }
    // Junction iex (between exons iex and iex+1) of a transcript.
    template<class Tr> bool allows(const Tr& t, uint64 iex) const {
        if (t.canonSJ[iex]<0 || t.sjAnnot[iex]!=0) return true; // only canonical novel junctions are filtered
        return contains(t.exons[iex][EX_G]+t.exons[iex][EX_L], t.exons[iex+1][EX_G]-1);
    }
    template<class Tr> bool allowsAll(const Tr& t) const {
        for (uint64 iex=0; iex+1<t.nExons; iex++)
            if (!allows(t,iex)) return false;
        return true;
    }
private:
    struct Junctions {std::vector<uint64> start,end;};
    std::shared_ptr<const Junctions> data;
};
#endif
