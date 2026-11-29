/*
 * SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
 *
 * SPDX-License-Identifier: GPL-3.0-only
 */

#include <Rcpp.h>

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <limits>
#include <queue>

#include "msdata.hpp"
#include "msdata-eic.h"

// #define LOG_EIC

namespace {

class SimpleTimer
{
    using clock = std::chrono::steady_clock;
    
    clock::time_point startTime;
    bool running, enabled;
    
public:
    SimpleTimer(bool e = true) : running(false), enabled(e) {}
    
    void start(const std::string &msg = "")
    {
        if (!enabled)
            return;
        
        if (!msg.empty())
            Rcpp::Rcout << msg << ": ";
        startTime = clock::now();
        running = true;
    }
    
    double stop(void)
    {
        if (!running || !enabled)
            return 0.0;
        const auto end = clock::now();
        running = false;
        const double ms = std::chrono::duration_cast<std::chrono::duration<double, std::milli>>(end - startTime).count();
        
        if (ms >= 1000.0)
            Rcpp::Rcout << std::fixed << std::setprecision(3) << (ms / 1000.0) << " s\n";
        else
            Rcpp::Rcout << std::fixed << std::setprecision(3) << ms << " ms\n";
        
        return ms;
    }
};
    
SpectrumRawTypes::Time medianRTDiff(const std::vector<SpectrumRawTypes::Time> &times)
{
    if (times.size() < 2)
        return 0.0;
    std::vector<SpectrumRawTypes::Time> diffs(times.size() - 1, 0);
    for (size_t i=1; i<times.size(); ++i)
        diffs[i - 1] = times[i] - times[i - 1];
    return median(diffs);
}

std::pair<std::vector<size_t>, std::vector<SpectrumRawTypes::Time>> fillRTGaps(const std::vector<SpectrumRawTypes::Time> &EICTimes,
                                                                               SpectrumRawTypes::Time medRTDiff,
                                                                               SpectrumRawTypes::Time maxGap)
{
    // NOTE: Bruker TIMS data (and maybe others?) seem to omit zero intensity scans, leading to time gaps. Since
    // this leads to incorrect EICs, we pad here. To detect gaps, we take the median difference between scans
    // and assume a gap is at least X higher than that.
    
    
    if (EICTimes.empty())
        return std::make_pair(std::vector<size_t>(), std::vector<SpectrumRawTypes::Time>());
    if (EICTimes.size() == 1)
        return std::make_pair(std::vector<size_t>(1, 0), EICTimes);
    
    std::vector<size_t> filledInds;
    std::vector<SpectrumRawTypes::Time> filledTimes;
    const size_t fakeIndex = EICTimes.size();
    
    for (size_t i=0; i<EICTimes.size(); ++i)
    {
        filledInds.push_back(i);
        filledTimes.push_back(EICTimes[i]);
        if (i == (EICTimes.size() - 1))
            break;
        
        const auto diff = EICTimes[i + 1] - EICTimes[i];
        if (diff > maxGap) // add dummy point after current
        {
            filledInds.push_back(fakeIndex);
            filledTimes.push_back(EICTimes[i] + medRTDiff);
            if (diff > (medRTDiff * 2.0)) // add dummy point before next
            {
                filledInds.push_back(fakeIndex);
                filledTimes.push_back(EICTimes[i + 1] - medRTDiff);
            }
        }
    }
    
    return std::make_pair(std::move(filledInds), std::move(filledTimes));
}

template <typename T> using summedFrame = std::pair<std::vector<T>, std::vector<SpectrumRawTypes::Intensity>>;

template <typename T>
summedFrame<T> fillSummedFrameData(const summedFrame<T> &data, const std::vector<T> &allXs, T start, T end)
{
    summedFrame<T> ret;
    if (allXs.empty())
        return ret;
    
    size_t dataInd = 0;
    auto it = (start == 0.0) ? allXs.begin() : std::lower_bound(allXs.begin(), allXs.end(), start);
    for (; it != allXs.end() && (end == 0.0 || *it < end); ++it)
    {
        if (dataInd < data.first.size() && compareTol(data.first[dataInd], *it))
        {
            ret.first.push_back(*it);
            ret.second.push_back(data.second[dataInd]);
            ++dataInd;
        }
        else
        {
            ret.first.push_back(*it);
            ret.second.push_back(0);
        }
    }

    return ret;
}
    

template <typename T> void smoothSummedFrameData(summedFrame<T> &data, unsigned window, T start, T end, bool pad)
{
    if (data.first.size() < 3 || window < 1)
        return;
    
    if (pad)
    {
        // pad to get smoothing right
        T minDiff = 0;
        for (size_t i=1; i<data.first.size(); ++i)
        {
            const auto diff = data.first[i] - data.first[i-1];
            if (minDiff == 0 || diff < minDiff)
                minDiff = diff;
        }
        if (minDiff > 0.0)
        {
            auto startDiff = data.first.front() - start;
            for (unsigned i=0; i<window && startDiff>0.0; ++i)
            {
                const auto m = std::max(data.first.front() - minDiff, start);
                data.first.insert(data.first.begin(), m);
                data.second.insert(data.second.begin(), 0);
                startDiff -= minDiff;
                // Rcpp::Rcout << "pad start: " << m << "/" << startDiff << "\n";
            }
            auto endDiff = end - data.first.back();
            for (unsigned i=0; i<window && endDiff>0.0; ++i)
            {
                const auto m = std::min(data.first.back() + minDiff, end);
                data.first.push_back(m);
                data.second.push_back(0);
                endDiff -= minDiff;
                // Rcpp::Rcout << "pad end: " << m << "/" << endDiff << "\n";
            }
        }
    }

    data.second = movingAverage(data.second, window);
}

template <typename T> std::tuple<T, T, SpectrumRawTypes::Intensity> summedFrameProps(const summedFrame<T> &data, T start, T end)
{
    T wm = 0.0, bp = 0.0;
    SpectrumRawTypes::Intensity totInten = 0, maxInten = 0;
    for (size_t i=0; i<data.first.size(); ++i)
    {
        // omit smoothing extension range
        // NOTE: assume data is sorted
        if (data.first[i] < start)
            continue;
        if (end != 0.0 && data.first[i] > end)
            break;
        
        // Rcpp::Rcout << "summedFrameProps: " << data.first[i] << "/" << data.second[i] << "\n";
        
        wm += (data.first[i] * data.second[i]);
        totInten += data.second[i];
        if (data.second[i] > maxInten)
        {
            maxInten = data.second[i];
            bp = data.first[i];
        }
    }
    
    if (totInten > 0)
        wm /= totInten;

    return std::make_tuple(wm, bp, maxInten);
}

template<typename T> Rcpp::List convertEICProfilesToR(const T &profiles, const char *name)
{
    Rcpp::List ret(profiles.size());
    for (size_t i=0; i<profiles.size(); ++i)
    {
        Rcpp::NumericMatrix mat(profiles[i].first.size(), 2);
        for (size_t j=0; j<profiles[i].first.size(); ++j)
        {
            mat(j, 0) = profiles[i].first[j];
            mat(j, 1) = profiles[i].second[j];
        }
        Rcpp::colnames(mat) = Rcpp::CharacterVector::create(name, "intensity");
        ret[i] = mat;
    }
    return ret;
}

struct MergedEICRange
{
    NumRange<SpectrumRawTypes::Mass> mz;
    NumRange<SpectrumRawTypes::Mobility> mob;
};

struct TimeSegment
{
    NumRange<SpectrumRawTypes::Time> time;
    std::vector<MergedEICRange> ranges; // sorted by mz.start, disjoint in m/z
};

// Merge a list of MergedEICRange entries (sorted by mz.start) into disjoint m/z clusters,
// accumulating the mobility bounding box of each cluster.
std::vector<MergedEICRange> mergeEICRanges(std::vector<MergedEICRange> entries)
{
    std::vector<MergedEICRange> merged;
    if (entries.empty())
        return merged;
    std::sort(entries.begin(), entries.end(),
              [](const MergedEICRange &a, const MergedEICRange &b) { return a.mz.start < b.mz.start; });
    merged.push_back(entries.front());
    for (size_t i=1; i<entries.size(); ++i)
    {
        const auto &e = entries[i];
        auto &last = merged.back();
        // open-ended mz.end (== 0) absorbs everything to its right
        if (last.mz.end == 0.0 || e.mz.start <= last.mz.end)
        {
            if (last.mz.end != 0.0 && (e.mz.end == 0.0 || e.mz.end > last.mz.end))
                last.mz.end = e.mz.end;
            // mobility bounding box: 0 means open, so merged is open if either is open
            last.mob.start = (last.mob.start <= 0.0 || e.mob.start <= 0.0) ? 0.0 : std::min(last.mob.start, e.mob.start);
            last.mob.end = (last.mob.end == 0.0 || e.mob.end == 0.0) ? 0.0 : std::max(last.mob.end, e.mob.end);
        }
        else
            merged.push_back(e);
    }
    return merged;
}

// Build the per-time-segment merged m/z clusters used by sfunc() in getEICList() to pre-filter peaks. When
// startTimes/endTimes are scalar a single segment is produced. Otherwise the time axis is partitioned so that each
// spectrum only considers the m/z clusters of EICs that are actually active at its retention time. To guard against a
// worst-case explosion of segments (every EIC having a distinct time window) the time axis is bucketed into at most
// maxSegments uniform bins.
static std::vector<TimeSegment> buildTimeSegments(const std::vector<SpectrumRawTypes::Mass> &startMZs,
                                                  const std::vector<SpectrumRawTypes::Mass> &endMZs,
                                                  const std::vector<SpectrumRawTypes::Time> &startTimes,
                                                  const std::vector<SpectrumRawTypes::Time> &endTimes,
                                                  const std::vector<SpectrumRawTypes::Mobility> &startMobs,
                                                  const std::vector<SpectrumRawTypes::Mobility> &endMobs,
                                                  SpectrumRawTypes::Time maxTime, SpectrumRawTypes::Mass extMZ,
                                                  SpectrumRawTypes::Mobility extMob)
{
    const auto inf = std::numeric_limits<SpectrumRawTypes::Time>::infinity();
    const size_t EICCount = startMZs.size();
    const bool hasMob = !startMobs.empty();
    const bool scalarTime = (startTimes.size() == 1);

    const auto eicMZLo = [&](size_t i) { return startMZs[i] - extMZ; };
    const auto eicMZHi = [&](size_t i) { return (endMZs[i] == 0.0) ? 0.0 : (endMZs[i] + extMZ); };
    const auto eicMobLo = [&](size_t i) { return (hasMob) ? (startMobs[i] - extMob) : 0.0; };
    const auto eicMobHi = [&](size_t i) { return (!hasMob || endMobs[i] == 0.0) ? 0.0 : (endMobs[i] + extMob); };
    const auto eicTLo = [&](size_t i) { return (scalarTime) ? startTimes[0] : startTimes[i]; };
    const auto eicTHi = [&](size_t i)
    {
        const auto te = (scalarTime) ? endTimes[0] : endTimes[i];
        return (te == 0.0) ? inf : te;
    };

    // Determine the time boundaries that partition the axis into segments.
    std::vector<SpectrumRawTypes::Time> bounds;
    if (scalarTime)
        bounds = { -inf, inf }; // single segment covering everything
    else
    {
        const auto gMinT = *std::min_element(startTimes.begin(), startTimes.end());
        auto gMaxT = maxTime;
        for (size_t i=0; i<EICCount; ++i)
        {
            if (endTimes[i] != 0.0 && endTimes[i] > gMaxT)
                gMaxT = endTimes[i];
        }
        // collect unique boundaries
        std::vector<SpectrumRawTypes::Time> uniq;
        uniq.reserve(2 * EICCount + 2);
        uniq.push_back(-inf);
        uniq.push_back(inf);
        for (size_t i=0; i<EICCount; ++i)
        {
            uniq.push_back(startTimes[i]);
            if (endTimes[i] != 0.0)
                uniq.push_back(endTimes[i]);
        }
        std::sort(uniq.begin(), uniq.end());
        uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
        if (uniq.size() <= 1024)
            bounds = std::move(uniq);
        else
        {
            // bucket into uniform bins to bound the number of segments
            const size_t maxSegments = 256;
            const auto step = (gMaxT - gMinT) / static_cast<SpectrumRawTypes::Time>(maxSegments);
            bounds.reserve(maxSegments + 2);
            bounds.push_back(-inf);
            for (size_t b=1; b<maxSegments; ++b)
                bounds.push_back(gMinT + step * static_cast<SpectrumRawTypes::Time>(b));
            bounds.push_back(inf);
        }
    }

    std::vector<TimeSegment> segs;
    segs.reserve(bounds.size() - 1);
    for (size_t s=0; s + 1 < bounds.size(); ++s)
    {
        const auto tLo = bounds[s], tHi = bounds[s + 1];
        std::vector<MergedEICRange> active;
        for (size_t i=0; i<EICCount; ++i)
        {
            // Use the same inclusive RT tolerance as scan selection and EIC processing.
            if (timeLTE(eicTLo(i), tHi) && timeGTE(eicTHi(i), tLo))
                active.push_back({ makeNumRange(static_cast<SpectrumRawTypes::Mass>(eicMZLo(i)),
                                                static_cast<SpectrumRawTypes::Mass>(eicMZHi(i))),
                                   makeNumRange(static_cast<SpectrumRawTypes::Mobility>(eicMobLo(i)),
                                                static_cast<SpectrumRawTypes::Mobility>(eicMobHi(i))) });
        }
        // map the +inf sentinel back to the 0 == open-ended convention used by NumRange
        const auto segEnd = (tHi == inf) ? static_cast<SpectrumRawTypes::Time>(0.0) : tHi;
        segs.push_back({ makeNumRange(tLo, segEnd), mergeEICRanges(std::move(active)) });
    }
    return segs;
}

}


void EIC::setSummedFrameMZ()
{
    if (empty() || updateSumMZIndex >= mzs.size())
        return;
    
    const auto updateTime = getUpdateSumMZTime();
    
#ifdef LOG_EIC
    Rcpp::Rcout << "EIC set MZ: " << updateSumMZIndex << " @ " << updateTime << std::endl;
#endif
    
    while (!mzSummer.empty() && (updateTime - mzSummer.frontTime()) > sumWindowMZ)
        mzSummer.pop();
    
    auto summedMZFrame = mzSummer.get();
#ifdef LOG_EIC
    Rcpp::Rcout << "  EIC mz frame: " << summedMZFrame.first.size() << "/" << summedMZFrame.second.size() << std::endl;
    for (size_t i=0; i<std::min(summedMZFrame.first.size(), size_t(5)); ++i)
        Rcpp::Rcout << "    " << summedMZFrame.first[i] << "/" << summedMZFrame.second[i] << std::endl;
#endif
    if (smoothWindowMZ > 0)
        smoothSummedFrameData(summedMZFrame, smoothWindowMZ, mzStart - smoothExtMZ, mzEnd + smoothExtMZ, true);
    const auto propsMZ = summedFrameProps(summedMZFrame, mzStart, mzEnd);
#ifdef LOG_EIC
    Rcpp::Rcout << "  EIC mz props: " << std::get<0>(propsMZ) << "/" << std::get<1>(propsMZ) << std::endl;
#endif
    mzs[updateSumMZIndex] = std::get<0>(propsMZ); mzsBP[updateSumMZIndex] = std::get<1>(propsMZ);
    intensitiesBP[updateSumMZIndex] = std::get<2>(propsMZ);
    if (saveMZProfiles)
        mzProfiles[updateSumMZIndex] = std::move(summedMZFrame);
    
    ++updateSumMZIndex;
}

void EIC::setSummedFrameMob()
{
    if (empty() || updateSumMobIndex >= mobilities.size())
        return;
    
    const auto updateTime = getUpdateSumMobTime();
    
#ifdef LOG_EIC
    Rcpp::Rcout << "EIC set Mob: " << updateSumMobIndex << " @ " << updateTime << std::endl;
#endif
    
    while (!mobSummer.empty() && (updateTime - mobSummer.frontTime()) > sumWindowMob)
        mobSummer.pop();
    
    auto summedMobFrame = mobSummer.get();
#ifdef LOG_EIC
    Rcpp::Rcout << "  EIC mob frame: " << summedMobFrame.first.size() << "/" << summedMobFrame.second.size() << std::endl;
    for (size_t i=0; i<std::min(summedMobFrame.first.size(), size_t(5)); ++i)
        Rcpp::Rcout << "    " << summedMobFrame.first[i] << "/" << summedMobFrame.second[i] << std::endl;
#endif
    summedMobFrame = fillSummedFrameData(summedMobFrame, allMobilities, mobStart - smoothExtMob, mobEnd + smoothExtMob);
    if (smoothWindowMob > 0)
        smoothSummedFrameData(summedMobFrame, smoothWindowMob, mobStart - smoothExtMob, mobEnd + smoothExtMob, false);
    const auto propsMob = summedFrameProps(summedMobFrame, mobStart, mobEnd);
#ifdef LOG_EIC
    Rcpp::Rcout << "  EIC mob props: " << std::get<0>(propsMob) << "/" << std::get<1>(propsMob) << std::endl;
#endif
    mobilities[updateSumMobIndex] = std::get<0>(propsMob); mobilitiesBP[updateSumMobIndex] = std::get<1>(propsMob);
    intensitiesBPMob[updateSumMobIndex] = std::get<2>(propsMob);
    if (saveEIMs)
        EIMs[updateSumMobIndex] = std::move(summedMobFrame);
    
    ++updateSumMobIndex;
}

void EIC::updateFrameSummer(SpectrumRawTypes::Time curTime)
{
    if (empty())
        return;

    while (!mzSummer.empty() && (curTime - getUpdateSumMZTime()) > sumWindowMZ)
        setSummedFrameMZ();
    mzSummer.add(curTime, std::move(curPoint.allMZs), std::move(curPoint.allIntsMZs));
    
    if (mode == EICMode::FULL)
    {
        while (!mobSummer.empty() && (curTime - getUpdateSumMobTime()) > sumWindowMob)
            setSummedFrameMob();
        mobSummer.add(curTime, std::move(curPoint.allMobs), std::move(curPoint.allIntsMobs));
    }
}

void EIC::commitPoints(SpectrumRawTypes::Scan curScanInd)
{
    scanInds.push_back(curScanInd);
    intensities.push_back(curPoint.intensity);
    if (mode == EICMode::FULL || mode == EICMode::FULL_MZ)
    {
        intensitiesBP.push_back(curPoint.intensityBP);
        mzMins.push_back(curPoint.mzMin);
        mzMaxs.push_back(curPoint.mzMax);
        // NOTE: for IMS data below will be overwritten later by setSummedFrameMZ()
        mzs.push_back((curPoint.intensity > 0.0) ? (curPoint.mz / curPoint.intensity) : 0.0);
        mzsBP.push_back(curPoint.mzBP);
    }
    if (withMob && saveMZProfiles && (mode == EICMode::FULL || mode == EICMode::FULL_MZ))
        mzProfiles.emplace_back(std::make_pair(std::vector<SpectrumRawTypes::Mass>(), std::vector<SpectrumRawTypes::Intensity>()));
    if (withMob && mode == EICMode::FULL)
    {
        mobMins.push_back(curPoint.mobMin);
        mobMaxs.push_back(curPoint.mobMax);
        // will be set by updateFrameSummer()
        mobilities.push_back(0);
        intensitiesBPMob.push_back(0);
        mobilitiesBP.push_back(0);
        if (saveEIMs)
            EIMs.emplace_back(std::make_pair(std::vector<SpectrumRawTypes::Mobility>(), std::vector<SpectrumRawTypes::Intensity>()));
    }
}

void EIC::addPoint(SpectrumRawTypes::Mass mz, SpectrumRawTypes::Intensity inten)
{
    if (inten == 0.0)
        return;
    
    curPoint.intensity += inten;
    
    if ((mode == EICMode::FULL || mode == EICMode::FULL_MZ))
    {
        if (curPoint.mzMin == 0.0 || mz < curPoint.mzMin)
            curPoint.mzMin = mz;
        if (mz > curPoint.mzMax)
            curPoint.mzMax = mz;
        if (!withMob)
        {
            curPoint.mz += mz * inten;
            if (inten > curPoint.intensityBP)
            {
                curPoint.intensityBP = inten;
                curPoint.mzBP = mz;
            }
        }
    }
}

void EIC::addPoint(SpectrumRawTypes::Mass mz, SpectrumRawTypes::Mobility mob, SpectrumRawTypes::Intensity inten)
{
    if (inten == 0.0)
        return;
    
    // if (!pointMZInRange(mz) || !pointMobInRange(mob))
    //     Rcpp::Rcout << "addPoint mob: " << mz << "/" << mob << "\t" << inten << "\t" << curPoint.mzMin << "/" << curPoint.mzMax << "/" << smoothExtMZ << std::endl;
    
    if (mode == EICMode::FULL || mode == EICMode::FULL_MZ)
    {
        // add data for frame summers
        // NOTE: if point is outside mz/mob range then it is a smoothing extension point
        
        if (pointMobInRange(mob))
        {
            curPoint.allMZs.push_back(mz);
            curPoint.allIntsMZs.push_back(inten);
        }
        if (mode == EICMode::FULL && pointMZInRange(mz))
        {
            curPoint.allMobs.push_back(mob);
            curPoint.allIntsMobs.push_back(inten);
        }
        
        // Rcpp::Rcout << "  addPoint mob: " << mz << "/" << mob << "/" << inten  << std::endl;
    }
    
    if (!pointMZInRange(mz) || !pointMobInRange(mob))
        return; // out of range (but may be in extension range, as that should've been checked before calling addPoint())

    addPoint(mz, inten);
    
    if (mode == EICMode::FULL)
    {
        if (curPoint.mobMin == 0.0 || mob < curPoint.mobMin)
            curPoint.mobMin = mob;
        if (mob > curPoint.mobMax)
            curPoint.mobMax = mob;
    }
}

void EIC::commit(SpectrumRawTypes::Scan curScanInd, SpectrumRawTypes::Time curTime)
{
    const auto prevScanInd = (empty()) ? 0 : scanInds.back();
    
    if (curPoint.intensity > 0)
    {
        commitPoints(curScanInd);
        if (curPoint.intensity > maxIntensity)
            maxIntensity = curPoint.intensity;
        if (mode == EICMode::FULL || mode == EICMode::FULL_MZ)
        {
            if (withMob)
                updateFrameSummer(curTime);
        }
    }
    
    if (minAdjIntensity > 0.0 && ((!enoughTimeAboveThr && minAdjTime > 0.0) ||
        (!enoughPointsAboveThr && minAdjPoints > 0)))
    {
        // if first point, gap in scans, or below intensity threshold, reset
        if (curPoint.intensity == 0.0 || scanInds.size() == 1 || prevScanInd != (curScanInd - 1) ||
            !numberGTE(curPoint.intensity, minAdjIntensity))
        {
            // Rcpp::Rcout << "Stop! EIC: " << i << "/" << j << "/" << specMetaMS.scans[curScanInd] << "/" << curTime << "/" << curPoint.intensity << "/" << minEICAdjPoints << "/" << adjPointsAboveThr << "\n";
            startTimeAboveThr = 0.0;
            adjPointsAboveThr = 0;   
        }
        if (numberGTE(curPoint.intensity, minAdjIntensity))
        {
            if (minAdjTime > 0.0)
            {
                if (startTimeAboveThr == 0.0)
                    startTimeAboveThr = curTime;
                else if (numberGTE(curTime - startTimeAboveThr, minAdjTime))
                    enoughTimeAboveThr = true;
                // Rcpp::Rcout << "above: EIC: " << curTime << "/" << curPoint.intensity << "/" << minAdjTime << "/" <<
                    // (curTime - startTimeAboveThr) << "/" << startTimeAboveThr << "\n";
            }
            if (minAdjPoints > 0)
            {
                ++adjPointsAboveThr;
                // Rcpp::Rcout << "above: EIC: " << i << "/" << j << "/" << specMetaMS.scans[curScanInd] << "/" << curTime << "/" << curPoint.intensity << "/" << minEICAdjPoints << "/" << adjPointsAboveThr << "\n";
                if (adjPointsAboveThr >= minAdjPoints)
                    enoughPointsAboveThr = true;
            }
        }
    }
    
    curPoint.clear();
    // Rcpp::Rcout << "Cleared!\n";
}

void EIC::snapAndAggregateToMS1(const std::vector<SpectrumRawTypes::Time> &MS1Times)
{
    if (empty())
        return;
    if (MS1Times.empty())
    {
        clear();
        return;
    }
    
    std::vector<SpectrumRawTypes::Scan> snappedScans;
    std::vector<SpectrumRawTypes::Intensity> snappedInts;
    SpectrumRawTypes::Intensity curInten = 0.0;
    unsigned curCount = 0;
    
    auto commit = [&snappedScans, &snappedInts, &curInten, &curCount](SpectrumRawTypes::Scan s)
    {
        if (curCount > 0)
        {
            snappedScans.push_back(s);
            snappedInts.push_back(curInten / static_cast<SpectrumRawTypes::Intensity>(curCount));
        }
        curInten = 0.0;
        curCount = 0;
    };
    
    auto curMS1It = MS1Times.begin();
    for (size_t i=0; i<scanInds.size(); ++i)
    {
        auto MS1It = std::lower_bound(curMS1It, MS1Times.end(), EICTimes[scanInds[i]]);
        if (MS1It == MS1Times.begin())
            continue;
        MS1It = std::prev(MS1It);
        
        if (curMS1It != MS1It)
        {
            // new MS1 time, commit previous
            // Rcpp::Rcout << "Commit: " << std::distance(MS1Times.begin(), curMS1It) << "/"
            //             << *curMS1It << "/" << curInten << "/" << curCount << std::endl;
            commit(std::distance(MS1Times.begin(), curMS1It));
            curMS1It = MS1It;
        }
        
        ++curCount;
        curInten += intensities[i];
        // Rcpp::Rcout << "Snap: " << std::distance(MS1Times.begin(), curMS1It) << "/" << *curMS1It << "/" << EICTimes[scanInds[i]] << "/" << intensities[i] << std::endl;
    }
    
    // Rcpp::Rcout << "Commit final: " << std::distance(MS1Times.begin(), curMS1It) << "/"
    //             << *curMS1It << "/" << curInten << "/" << curCount << std::endl;
    commit(std::distance(MS1Times.begin(), curMS1It)); // flush final
    
    scanInds = std::move(snappedScans);
    intensities = std::move(snappedInts);
    
    // NOTE: this does _not_ update EICTimes
    // UNDONE: update other things, so that non-simple EICs can also work?
}

void EIC::pad(SpectrumRawTypes::Scan scanStart, SpectrumRawTypes::Scan scanEnd)
{
    if (empty())
    {
        scanInds = { scanStart, scanEnd };
        intensities.resize(2, 0.0);
        return;
    }

    std::vector<SpectrumRawTypes::Scan> paddedScans;
    std::vector<SpectrumRawTypes::Intensity> paddedInts;
    
    for (auto it=scanInds.begin(); it!=scanInds.end(); )
    {
        if (*it > 0)
        {
            // add zero point if previous was missing in EIC and within the RT range
            const auto prevScanInd = *it - 1;
            if ((paddedScans.empty() || prevScanInd != paddedScans.back()) && prevScanInd >= scanStart)
                
            {
                paddedScans.push_back(prevScanInd);
                paddedInts.push_back(0.0);
            }
        }
        
        // add EIC point
        paddedScans.push_back(*it);
        paddedInts.push_back(intensities[std::distance(scanInds.begin(), it)]);
        
        // add zero point if next is missing in EIC
        const auto nextScanInd = *it + 1;
        ++it;
        if ((it == scanInds.end() || *it != nextScanInd) && nextScanInd <= scanEnd)
        {
            paddedScans.push_back(nextScanInd);
            paddedInts.push_back(0.0);
        }
    }
    
    // add start/stop points if needed
    if (paddedScans.empty() || paddedScans.front() > scanStart)
    {
        paddedScans.insert(paddedScans.begin(), scanStart);
        paddedInts.insert(paddedInts.begin(), 0.0);
    }
    if (paddedScans.empty() || paddedScans.back() < scanEnd)
    {
        paddedScans.push_back(scanEnd);
        paddedInts.push_back(0.0);
    }
    
    scanInds = std::move(paddedScans);
    intensities = std::move(paddedInts);
}

void EIC::finalizeSummers()
{
    if (empty())
        return;

    // fill in left-over trailing scans
    while (!mzSummer.empty() && updateSumMZIndex < mzs.size())
        setSummedFrameMZ();
    while (!mobSummer.empty() && updateSumMobIndex < mobilities.size())
        setSummedFrameMob();
}        


void SimpleEIC::fillGaps(SpectrumRawTypes::Time medRTDiff, SpectrumRawTypes::Time maxGap, bool pad,
                         SpectrumRawTypes::Time timeStart, SpectrumRawTypes::Time timeEnd)
{
    if (times.size() < 2)
        return;
    
    auto filled = fillRTGaps(times, medRTDiff, maxGap);
    auto &filledTimes = filled.second;
    std::vector<SpectrumRawTypes::Intensity> filledInts(filled.first.size(), 0.0);
    // fill in intensities of existing time points, leave gaps at zero intensity
    for (size_t i=0; i<filled.first.size(); ++i)
    {
        if (filled.first[i] < times.size())
            filledInts[i] = intensities[filled.first[i]];
    }
    
    // check if padding is needed, eg in case front/back fell in gap
    if (pad)
    {
        // add two points in front/back: one just before/after the first/last and the other at the start/end
        // time range
        auto diff = filledTimes.front() - timeStart;
        if (diff > maxGap)
        {
            filledTimes.insert(filledTimes.begin(), filledTimes.front() - medRTDiff);
            filledInts.insert(filledInts.begin(), 0.0);
            if (diff >= (medRTDiff * 2.0))
            {
                filledTimes.insert(filledTimes.begin(), timeStart);
                filledInts.insert(filledInts.begin(), 0.0);
            }
        }
        diff = timeEnd - filledTimes.back();
        if (diff > maxGap)
        {
            filledTimes.push_back(filledTimes.back() + medRTDiff);
            filledInts.push_back(0.0);
            if (diff >= (medRTDiff * 2.0))
            {
                filledTimes.push_back(timeEnd);
                filledInts.push_back(0.0);
            }
        }
    }
    
    times = std::move(filledTimes);
    intensities = std::move(filledInts);
}


// [[Rcpp::export]]
Rcpp::List getEICList(const MSReadBackend &backend, const std::vector<SpectrumRawTypes::Mass> &startMZs,
                      const std::vector<SpectrumRawTypes::Mass> &endMZs,
                      const std::vector<SpectrumRawTypes::Time> &startTimes,
                      const std::vector<SpectrumRawTypes::Time> &endTimes,
                      const std::vector<SpectrumRawTypes::Mobility> &startMobs,
                      const std::vector<SpectrumRawTypes::Mobility> &endMobs,
                      SpectrumRawTypes::Time maxGap, SpectrumRawTypes::Intensity minIntensityIMS,
                      int MSLevel, const std::vector<SpectrumRawTypes::Mass> &precursorMZs,
                      const std::vector<SpectrumRawTypes::Mass> &fixedIsolationWidth,
                      const std::string &mode = "simple", SpectrumRawTypes::Time sumWindowMZ = 0,
                      SpectrumRawTypes::Time sumWindowMob = 0, unsigned smoothWindowMZ = 3,
                      unsigned smoothWindowMob = 3, SpectrumRawTypes::Mass smoothExtMZ = 0,
                      SpectrumRawTypes::Mobility smoothExtMob = 0, bool saveMZProfiles = false, bool saveEIMs = false,
                      bool pad = false, SpectrumRawTypes::Intensity minEICIntensity = 0,
                      SpectrumRawTypes::Time minEICAdjTime = 0, unsigned minEICAdjPoints = 0,
                      SpectrumRawTypes::Intensity minEICAdjIntensity = 0, unsigned topMost = 0, bool KWM = true)
{
    // NOTE: startTimes/endTimes may be length one vectors, in which case they are used for all EICs
    
    struct AllPeaks
    {
        std::vector<SpectrumRawTypes::Scan> indices;
        std::vector<SpectrumRawTypes::Mass> mzs;
        std::vector<SpectrumRawTypes::Intensity> intensities;
        std::vector<SpectrumRawTypes::Mobility> mobilities;
        std::vector<SpectrumRawTypes::Scan> MSMSFrameIndices;
        AllPeaks() = default;
        void reserve(size_t size, bool withMob, bool withIMSMSMS)
        {
            indices.reserve(size);
            mzs.reserve(size);
            intensities.reserve(size);
            if (withMob)
                mobilities.reserve(size);
            if (withIMSMSMS)
                MSMSFrameIndices.reserve(size);
        }
        void clear(void)
        {
            clearAndReleaseVec(indices);
            clearAndReleaseVec(mzs);
            clearAndReleaseVec(intensities);
            clearAndReleaseVec(mobilities);
            clearAndReleaseVec(MSMSFrameIndices);
        }
    };
    
    const auto EICCount = startMZs.size();
    if (EICCount == 0)
        return Rcpp::List();
    
    const auto eicMode = (mode == "simple") ? EICMode::SIMPLE : (mode == "full") ? EICMode::FULL : (mode == "full_mz") ? EICMode::FULL_MZ : EICMode::TEST;
    
    const auto &specMeta = backend.getSpecMetadata();
    const auto MSLev = (MSLevel == 1) ? SpectrumRawTypes::MSLevel::MS1 : SpectrumRawTypes::MSLevel::MS2;
    const auto &specMetaMS = (MSLev == SpectrumRawTypes::MSLevel::MS1) ? specMeta.first : specMeta.second;
    const auto &outTimes = specMeta.first.times; // we always output MS1 times
    
    const auto fixedIsoWidthRange = makeIsolationWidthRange(fixedIsolationWidth);
    
    if (eicMode != EICMode::SIMPLE)
    {
        if (MSLev != SpectrumRawTypes::MSLevel::MS1)
            Rcpp::stop("Only simple EICs supported for MS2");
        if (pad)
            Rcpp::stop("Padding only supported for simple EICs");
    }
    
    if (smoothWindowMZ == 0 || (eicMode != EICMode::FULL && eicMode != EICMode::FULL_MZ))
        smoothExtMZ = 0;
    if (smoothWindowMob == 0 || eicMode != EICMode::FULL)
        smoothExtMob = 0;
    
    SimpleTimer timer(true);
    
#if 1
    // Build a per-time-segment set of merged m/z clusters (each with a mobility bounding box)
    // so that sfunc() can pre-filter peaks tightly per spectrum.
    timer.start("Building time segments");
    const auto timeSegments = buildTimeSegments(startMZs, endMZs, startTimes, endTimes, startMobs, endMobs,
                                                (specMetaMS.times.empty()) ? 0.0 : specMetaMS.times.back(),
                                                smoothExtMZ, smoothExtMob);
    timer.stop();
    
    const auto sfunc = [&](const SpectrumRaw &spec, const SpectrumRawSelection &ssel, size_t)
    {
        // locate the time segment covering this spectrum's retention time
        const auto t = specMetaMS.times[ssel.index];
        auto sit = std::upper_bound(timeSegments.begin(), timeSegments.end(), t,
                                    [](SpectrumRawTypes::Time tt, const TimeSegment &s) { return tt < s.time.start; });
        if (sit == timeSegments.begin())
            return SpectrumRaw(); // before all EIC time windows
        --sit;
        if (sit->time.end != 0.0 && t >= sit->time.end)
            return SpectrumRaw(); // after all EIC time windows
        
        const auto &ranges = sit->ranges;
        if (ranges.empty())
            return SpectrumRaw();
        if (ranges.size() == 1 && ranges[0].mz.start <= 0.0 && ranges[0].mz.end == 0.0 &&
            ranges[0].mob.start <= 0.0 && ranges[0].mob.end == 0.0)
            return spec; // no filtering needed: a single fully-open cluster
        
        const bool hasMob = spec.hasMobilities();
        
        SpectrumRaw specf;
        size_t ri = 0; // forward-only pointer into the (m/z-sorted) clusters
        // NOTE: specs are mz sorted
        for (size_t i=0; i<spec.size(); ++i)
        {
            const auto mz = spec.getMZs()[i];
            while (ri < ranges.size() && ranges[ri].mz.end != 0.0 && ranges[ri].mz.end < mz)
                ++ri;
            if (ri == ranges.size())
                break; // beyond the last (closed) cluster: all remaining peaks are too high
            if (mz < ranges[ri].mz.start)
                continue; // in a gap between clusters
            
            if (hasMob)
            {
                const auto mob = spec.getMobilities()[i];
                if (mob < ranges[ri].mob.start || (ranges[ri].mob.end != 0.0 && mob > ranges[ri].mob.end))
                    continue;
                specf.append(mz, spec.getIntensities()[i], mob);
            }
            else
                specf.append(mz, spec.getIntensities()[i]);
        }
        return specf;
    };
#else
    const auto minMZ = (*(std::min_element(startMZs.begin(), startMZs.end()))) - smoothExtMZ;
    const auto maxMZ = (*(std::max_element(endMZs.begin(), endMZs.end()))) + smoothExtMZ;
    const auto minMob = (startMobs.empty()) ? 0 : (*(std::min_element(startMobs.begin(), startMobs.end())) - smoothExtMob);
    const auto maxMob = (endMobs.empty()) ? 0 : (*(std::max_element(endMobs.begin(), endMobs.end())) + smoothExtMob);
    
    const auto sfunc = [&](const SpectrumRaw &spec, const SpectrumRawSelection &ssel, size_t)
    {
        if (minMZ == 0.0 && maxMZ == 0.0 && minMob == 0.0 && maxMob == 0.0)
            return spec;
        
        const bool hasMob = spec.hasMobilities();
        
        // NOTE: specs are mz sorted
        const auto startIt = std::lower_bound(spec.getMZs().begin(), spec.getMZs().end(), minMZ);
        
        SpectrumRaw specf;
        for (size_t i=std::distance(spec.getMZs().begin(), startIt); i<spec.size(); ++i)
        {
            if (spec.getMZs()[i] > maxMZ)
                break;
            
            if (hasMob)
            {
                if (spec.getMobilities()[i] < minMob || (maxMob != 0.0 && spec.getMobilities()[i] > maxMob))
                    continue;
                specf.append(spec.getMZs()[i], spec.getIntensities()[i], spec.getMobilities()[i]);
            }
            else
                specf.append(spec.getMZs()[i], spec.getIntensities()[i]);
        }
        return specf;
    };
#endif
    
    // get scan selections: if EICCount is small, we minimize them to save file reads. For larger counts, we just read
    // the full min/max time range, as figuring out the specifics will take relatively long.
    // NOTE: for MS2 we sort out precursors later in case EICCount is large.
    std::vector<std::vector<SpectrumRawSelection>> scanSels(1);
    
    if (EICCount < 1000)
    {
        timer.start("Collecting all scans (selectively)");
        std::set<SpectrumRawSelection> allScanSelections;
        for (size_t i=0; i<startTimes.size(); ++i)
        {
            const auto sels = getSpecRawSelections(specMeta, makeNumRange(startTimes[i], endTimes[i]),
                                                   MSLev, (MSLev == SpectrumRawTypes::MSLevel::MS2) ? precursorMZs[i] : 0,
                                                   fixedIsoWidthRange, 0, true);
            for (const auto &sel : sels)
                allScanSelections.insert(sel);
        }
        for (const auto &sel : allScanSelections)
            scanSels[0].push_back(std::move(sel));
        timer.stop();
    }
    else
    {
        timer.start("Collecting all scans (range)");
        scanSels[0] = getSpecRawSelections(specMeta, makeNumRange(*std::min_element(startTimes.begin(), startTimes.end()),
                                                                  *std::max_element(endTimes.begin(), endTimes.end())),
                                                                  MSLev, 0, fixedIsoWidthRange, 0, true);
        timer.stop();
    }
    
    timer.start("Loading all MS spectra");
    auto allSpectra = applyMSData<SpectrumRaw>(backend, MSLev, scanSels, sfunc,
                                               minIntensityIMS, SpectrumRawTypes::MSSortType::MZ);
    timer.stop();
    if (allSpectra.empty())
        return Rcpp::List();
    
    timer.start("Merging all peaks");
    const auto totalPeaks = std::accumulate(allSpectra[0].begin(), allSpectra[0].end(), 0,
                                            [](size_t sum, const SpectrumRaw &spec) { return sum + spec.size(); });
    Rcpp::Rcout << "Total peaks: " << totalPeaks << std::endl;
    
    bool anySpecHasMob = false; // NOTE: assume all MS spectra have or have not IMS data (UNDONE?)
    for (size_t i=0; i<allSpectra[0].size(); ++i)
    {
        if (allSpectra[0][i].getMZs().empty())
            continue; // no peaks in this spectrum, need some to see if there are mobilities
        anySpecHasMob = allSpectra[0][i].hasMobilities();
        break;
    }
    
    if (!anySpecHasMob)
    {
        smoothExtMZ = 0;
        smoothExtMob = 0;
    }
    
    const bool doCheckMS2Prec = (MSLev == SpectrumRawTypes::MSLevel::MS2 && !precursorMZs.empty() &&
                                 std::find_if(precursorMZs.begin(), precursorMZs.end(), [](auto mz) { return mz != 0.0; }) != precursorMZs.end());
    
    AllPeaks allPeaksSorted;
    if (KWM)
    {
        allPeaksSorted.reserve(totalPeaks, anySpecHasMob, anySpecHasMob && doCheckMS2Prec);
        
        struct RunEntry
        {
            SpectrumRawTypes::Mass mz;
            size_t specInd;
            size_t peakInd;
        };
        
        // NOTE: std::priority_queue is a max-heap, so reverse the comparisons to obtain a min-heap on m/z
        const auto cmp = [](const RunEntry &a, const RunEntry &b)
        { return (a.mz == b.mz) ? (a.specInd > b.specInd) : (a.mz > b.mz); };
        std::priority_queue<RunEntry, std::vector<RunEntry>, decltype(cmp)> heap(cmp);
        
        for (size_t i=0; i<allSpectra[0].size(); ++i)
        {
            if (!allSpectra[0][i].getMZs().empty())
                heap.push({allSpectra[0][i].getMZs()[0], i, 0});
        }
        
        while (!heap.empty())
        {
            const auto e = heap.top();
            heap.pop();
            const auto &spec = allSpectra[0][e.specInd];
            
            allPeaksSorted.indices.push_back(scanSels[0][e.specInd].index);
            allPeaksSorted.mzs.push_back(e.mz);
            allPeaksSorted.intensities.push_back(spec.getIntensities()[e.peakInd]);
            if (anySpecHasMob)
            {
                allPeaksSorted.mobilities.push_back(spec.getMobilities()[e.peakInd]);
                if (doCheckMS2Prec)
                    allPeaksSorted.MSMSFrameIndices.push_back(scanSels[0][e.specInd].MSMSFrameIndices[0]);
            }
            
            if (e.peakInd + 1 < spec.size())
                heap.push({spec.getMZs()[e.peakInd + 1], e.specInd, e.peakInd + 1});
            else
                allSpectra[0][e.specInd].clear(); // run fully consumed: release its memory as early as possible
        }
        
        clearAndReleaseVec(allSpectra);
        timer.stop();
    }
    else
    {
        AllPeaks allPeaks;
        allPeaks.reserve(totalPeaks, anySpecHasMob, anySpecHasMob && doCheckMS2Prec);
        for (size_t i=0; i<allSpectra[0].size(); ++i)
        {
            if (allSpectra[0][i].getMZs().empty())
                continue; // no peaks in this spectrum
            
            allPeaks.indices.insert(allPeaks.indices.end(), allSpectra[0][i].size(), scanSels[0][i].index);
            allPeaks.mzs.insert(allPeaks.mzs.end(), allSpectra[0][i].getMZs().begin(), allSpectra[0][i].getMZs().end());
            allPeaks.intensities.insert(allPeaks.intensities.end(), allSpectra[0][i].getIntensities().begin(),
                                        allSpectra[0][i].getIntensities().end());
            if (anySpecHasMob)
            {
                allPeaks.mobilities.insert(allPeaks.mobilities.end(), allSpectra[0][i].getMobilities().begin(),
                                           allSpectra[0][i].getMobilities().end());
                if (doCheckMS2Prec)
                    allPeaks.MSMSFrameIndices.insert(allPeaks.MSMSFrameIndices.end(), allSpectra[0][i].size(),
                                                     scanSels[0][i].MSMSFrameIndices[0]);
            }
            
            allSpectra[0][i].clear();
        }
        clearAndReleaseVec(allSpectra);
        timer.stop();
        
        timer.start("Sorting all peaks");
        auto sortedInds = getSortedInds<std::vector<SpectrumRawTypes::Mass>, SpectrumRawTypes::Scan>(allPeaks.mzs);
        
        allPeaksSorted.reserve(allPeaks.indices.size(), anySpecHasMob, anySpecHasMob && doCheckMS2Prec);
        for (size_t i=0; i<sortedInds.size(); ++i)
        {
            const auto j = sortedInds[i];
            allPeaksSorted.indices.push_back(allPeaks.indices[j]);
            allPeaksSorted.mzs.push_back(allPeaks.mzs[j]);
            allPeaksSorted.intensities.push_back(allPeaks.intensities[j]);
            if (anySpecHasMob)
            {
                allPeaksSorted.mobilities.push_back(allPeaks.mobilities[j]);
                
                if (doCheckMS2Prec)
                    allPeaksSorted.MSMSFrameIndices.push_back(allPeaks.MSMSFrameIndices[j]);
            }
        }
        allPeaks.clear();
        clearAndReleaseVec(sortedInds);
        timer.stop();
    }
    
    timer.start("Processing EICs");
    std::vector<EIC> allEICs;
    std::vector<SpectrumRawTypes::Intensity> allEICMaxIntensities(EICCount);
    
    allEICs.reserve(EICCount);
    for (size_t i=0; i<EICCount; ++i)
        allEICs.emplace_back(specMetaMS.times, eicMode, anySpecHasMob, minEICAdjIntensity, minEICAdjTime,
                             minEICAdjPoints, backend.getMobilities(), sumWindowMZ, sumWindowMob, smoothWindowMZ,
                             smoothWindowMob, smoothExtMZ, smoothExtMob, saveMZProfiles, saveEIMs);
    
    #pragma omp parallel for
    for (size_t i=0; i<EICCount; ++i)
    {
        EIC &eic = allEICs[i];
        
        const auto mzStart = startMZs[i];
        const auto mzEnd = endMZs[i];
        const auto mzExtStart = (mzStart > 0.0) ? (mzStart - smoothExtMZ) : 0.0;
        const auto mzExtEnd = (mzEnd > 0.0) ? (mzEnd + smoothExtMZ) : 0.0;
        const auto timeStart = (startTimes.size() == 1) ? startTimes[0] : startTimes[i];
        const auto timeEnd = (endTimes.size() == 1) ? endTimes[0] : endTimes[i];
        const auto mobStart = (anySpecHasMob) ? startMobs[i] : 0.0, mobEnd = (anySpecHasMob) ? endMobs[i] : 0.0;
        const auto mobExtStart = (mobStart > 0.0) ? (mobStart - smoothExtMob) : 0.0;
        const auto mobExtEnd = (mobEnd > 0.0) ? (mobEnd + smoothExtMob) : 0.0;
        
        const auto itStart = std::lower_bound(allPeaksSorted.mzs.cbegin(), allPeaksSorted.mzs.cend(), mzExtStart);
        if (itStart == allPeaksSorted.mzs.cend() || *itStart > mzExtEnd)
            continue;
        const auto itEnd = (mzExtEnd == 0.0) ?
                                 allPeaksSorted.mzs.cend() :
                                 std::upper_bound(itStart, allPeaksSorted.mzs.cend(), mzExtEnd);
        const auto startInd = std::distance(allPeaksSorted.mzs.cbegin(), itStart);
        const auto endInd = std::distance(allPeaksSorted.mzs.cbegin(), itEnd);
        
        // sort subrange of indices to make sure we process peaks in scan order
        // NOTE: also sort by m/z and mobility to ensure that the order is not affected by eg the inclusion of EICs with
        // different ranges. It was observed that two mass peaks with the same intensity could affect the basepeak
        // assignment by inconsistent ordering.
        const auto sortedInds = (anySpecHasMob) ?
            getSortedInds3D(allPeaksSorted.indices.cbegin() + startInd, allPeaksSorted.indices.cbegin() + endInd,
                            allPeaksSorted.mzs.cbegin() + startInd, allPeaksSorted.mobilities.cbegin() + startInd) :
            getSortedInds2D(allPeaksSorted.indices.cbegin() + startInd, allPeaksSorted.indices.cbegin() + endInd,
                            allPeaksSorted.mzs.cbegin() + startInd);
        
        eic.setBoundaries(mzStart, mzEnd, mobStart, mobEnd);
        
        size_t curScanInd = allPeaksSorted.indices.size();
        bool init = true;
        for (size_t j=0; ; ++j)
        {
            const bool ended = j == sortedInds.size();
            if (ended && init)
                break; // nothing was done
            
            const auto allPeaksSortedInd = (ended) ? 0 : (startInd + sortedInds[j]);
            const auto scanInd = allPeaksSorted.indices[allPeaksSortedInd];
            
            //Rcpp::Rcout << "EIC: " << j << "/" << sortedInds.size() << "/" << specMetaMS.scans[curScanInd] << "/" << curScanInd << "/" << init << "/" << ended << "/" << startInd << "/" << endInd << "\n";
            
            if (ended || (!init && scanInd != curScanInd))
            {
                const auto curTime = specMetaMS.times[curScanInd];
                eic.commit(curScanInd, curTime);
                if (ended)
                    break;
                curScanInd = scanInd;
            }
            
            const auto time = specMetaMS.times[scanInd];
            if (!timeGTE(time, timeStart) || (timeEnd != 0.0 && !timeLTE(time, timeEnd)))
                continue;
            
            if (doCheckMS2Prec)
            {
                if (anySpecHasMob)
                {
                    const auto fi = allPeaksSorted.MSMSFrameIndices[allPeaksSortedInd];
                    if (!precWithinIsoWindow(precursorMZs[i], specMeta.second.MSMSFrames[scanInd].precursorMZs[fi],
                                             fixedIsoWidthRange, specMeta.second.MSMSFrames[scanInd].isolationRanges[fi]))
                        continue;
                }
                else
                {
                    if (!precWithinIsoWindow(precursorMZs[i], specMeta.second.precursorMZs[scanInd],
                                             fixedIsoWidthRange, specMeta.second.isolationRanges[scanInd]))
                    {
                        // Rcpp::Rcout << "Checking MS2 prec: " << i << "/" << scanInd << "/" << allPeaksSortedInd << "/" << precursorMZs[i] << "/" << specMeta.second.precursorMZs[scanInd] << "/" << specMeta.second.isolationRanges[scanInd].start << "/" << specMeta.second.isolationRanges[scanInd].end << "\n";
                        continue;
                    }
                }
            }
            
            //Rcpp::Rcout << "EIC: " << allPeaksSortedInd << "/" << j << "/" << specMetaMS.times[allPeaksSorted.indices[allPeaksSortedInd]] << "/" << mz << "/" << mzStart << "/" << mzEnd << "\n";
            const auto mz = allPeaksSorted.mzs[allPeaksSortedInd];
            const auto mob = (anySpecHasMob) ? allPeaksSorted.mobilities[allPeaksSortedInd] : 0;
            const auto inten = allPeaksSorted.intensities[allPeaksSortedInd];
            
            // skip check if outside smooth window.
            // NOTE: xxxExtStart/xxxExtEnd == xxxStart/xxxEnd if no smoothing is performed
            if (mz < mzExtStart || (mzExtEnd != 0.0 && mz > mzExtEnd) ||
                (anySpecHasMob && (mob < mobExtStart || (mobExtEnd != 0.0 && mob > mobExtEnd))))
                continue;
            
            if (init)
            {
                curScanInd = scanInd;
                init = false;
            }
            
            if (inten > 0)
            {
                if (anySpecHasMob)
                    eic.addPoint(mz, mob, inten);
                else
                    eic.addPoint(mz, inten);
            }
        }
        
        if (!eic.verifyAdjancency() || (minEICIntensity != 0.0 && eic.getMaxIntensity() < minEICIntensity))
        {
            eic.clear();
            continue;   
        }

        if (eicMode == EICMode::SIMPLE)
        {
            if (MSLev == SpectrumRawTypes::MSLevel::MS2)
                eic.snapAndAggregateToMS1(outTimes);
            
            if (pad)
            {
                // figure out start/stop scans
                auto startIt = std::lower_bound(outTimes.begin(), outTimes.end(), timeStart);
                if (startIt == outTimes.end())
                    startIt = outTimes.begin();
                auto endIt = (timeEnd == 0.0) ? outTimes.end() : std::lower_bound(startIt, outTimes.end(), timeEnd);
                if (endIt == outTimes.end() || (endIt != outTimes.begin() && *endIt > timeEnd))
                    --endIt;
                eic.pad(std::distance(outTimes.begin(), startIt), std::distance(outTimes.begin(), endIt));
            }
        }
        else if (eicMode == EICMode::FULL || eicMode == EICMode::FULL_MZ)
            eic.finalizeSummers();
        
        allEICMaxIntensities[i] = eic.getMaxIntensity();
    }
    
    allPeaksSorted.clear(); // no need for this anymore
    timer.stop();
    
    SpectrumRawTypes::Intensity minMaxIntens = 0.0;
    if (topMost > 0 && allEICMaxIntensities.size() > topMost)
    {
        timer.start("Determining EIC topMost...");
        auto sortedAEMI = allEICMaxIntensities;
        std::nth_element(sortedAEMI.begin(), sortedAEMI.begin() + (topMost-1), sortedAEMI.end(),
                         std::greater<SpectrumRawTypes::Intensity>());
        minMaxIntens = sortedAEMI[topMost-1];
        timer.stop();
    }
    
    timer.start("Converting EICs to R data");
    const auto medRTDiff = medianRTDiff(outTimes);
    Rcpp::List ret(EICCount);
    for (size_t i=0; i<EICCount; ++i)
    {
        auto &eic = allEICs[i];
        
        if (allEICMaxIntensities[i] < minMaxIntens)
        {
            // just clear the EIC so an empty will be added below. Note that we would clear the EIC at the end anyway.
            eic.clear();
        }
        
        if (eicMode == EICMode::SIMPLE)
        {
            SimpleEIC simpleEIC(eic, outTimes);
            if (maxGap > 0.0)
            {
                const auto timeStart = (startTimes.size() == 1) ? startTimes[0] : startTimes[i];
                const auto timeEnd = (endTimes.size() == 1) ? endTimes[0] : endTimes[i];
                simpleEIC.fillGaps(medRTDiff, maxGap, pad, timeStart, (timeEnd == 0.0) ? outTimes.back() : timeEnd);
            }
            
            auto mat = Rcpp::NumericMatrix(simpleEIC.size(), 2);
            for (size_t i=0; i<simpleEIC.size(); ++i)
            {
                mat(i, 0) = simpleEIC.getTimes()[i];
                mat(i, 1) = simpleEIC.getIntensities()[i];
            }
            Rcpp::colnames(mat) = Rcpp::CharacterVector::create("time", "intensity");
            ret[i] = mat;
        }
        else if (eicMode == EICMode::FULL && anySpecHasMob)
        {
            auto mat = Rcpp::NumericMatrix(eic.size(), 12);
            for (size_t i=0; i<eic.size(); ++i)
            {
                mat(i, 0) = outTimes[eic.getScanIndices()[i]];
                mat(i, 1) = eic.getIntensities()[i];
                mat(i, 2) = eic.getIntensitiesBP()[i];
                mat(i, 3) = eic.getIntensitiesBPMob()[i];
                mat(i, 4) = eic.getMZs()[i];
                mat(i, 5) = eic.getMZsBP()[i];
                mat(i, 6) = eic.getMZMins()[i];
                mat(i, 7) = eic.getMZMaxs()[i];
                mat(i, 8) = eic.getMobilities()[i];
                mat(i, 9) = eic.getMobMins()[i];
                mat(i, 10) = eic.getMobMaxs()[i];
                mat(i, 11) = eic.getMobilitiesBP()[i];
            }
            Rcpp::colnames(mat) = Rcpp::CharacterVector::create("time", "intensity", "intensityBP", "intensityBPMob",
                                                                "mz", "mzBP", "mzmin", "mzmax", "mobility", "mobmin",
                                                                "mobmax", "mobilityBP");
            ret[i] = mat;
        }
        else if (eicMode == EICMode::FULL || eicMode == EICMode::FULL_MZ)
        {
            auto mat = Rcpp::NumericMatrix(eic.size(), 7);
            for (size_t i=0; i<eic.size(); ++i)
            {
                mat(i, 0) = outTimes[eic.getScanIndices()[i]];
                mat(i, 1) = eic.getIntensities()[i];
                mat(i, 2) = eic.getIntensitiesBP()[i];
                mat(i, 3) = eic.getMZs()[i];
                mat(i, 4) = eic.getMZsBP()[i];
                mat(i, 5) = eic.getMZMins()[i];
                mat(i, 6) = eic.getMZMaxs()[i];
            }
            Rcpp::colnames(mat) = Rcpp::CharacterVector::create("time", "intensity", "intensityBP", "mz", "mzBP", "mzmin", "mzmax");
            ret[i] = mat;
        }
        else // if (eicMode == EICMode::TEST)
        {
            ret[i] = !eic.empty();
        }
        
        eic.clear(saveMZProfiles, saveEIMs); // free memory as EICs may consume a lot
    }
    
    if (maxGap > 0.0 && eicMode != EICMode::TEST)
    {
        // For padding we just have to add additional time points, EIC decompression will assume these are zero
        // intensity points.
        ret.attr("allXValues") = (fillRTGaps(outTimes, medRTDiff, maxGap)).second;
    }
    
    if (anySpecHasMob && (eicMode == EICMode::FULL || eicMode == EICMode::FULL_MZ) && saveMZProfiles)
    {
        Rcpp::List mzProfiles(EICCount);
        for (size_t i=0; i<EICCount; ++i)
        {
            const auto &eic = allEICs[i];
            if (eic.getMZProfiles().empty())
                continue;
            mzProfiles[i] = convertEICProfilesToR(eic.getMZProfiles(), "mz");
        }
        ret.attr("mzProfiles") = mzProfiles;
    }
    
    if (anySpecHasMob && eicMode == EICMode::FULL && saveEIMs)
    {
        Rcpp::List allEIMs(EICCount);
        for (size_t i=0; i<EICCount; ++i)
        {
            const auto &eic = allEICs[i];
            if (eic.getEIMs().empty())
                continue;
            allEIMs[i] = convertEICProfilesToR(eic.getEIMs(), "mobility");
        }
        ret.attr("EIMs") = allEIMs;
    }
    
    timer.stop();
    
    return ret;
}

// [[Rcpp::export]]
std::vector<SpectrumRawTypes::Intensity> doFillEIXIntensities(const std::vector<SpectrumRawTypes::Time> &allXValues,
                                                              const std::vector<SpectrumRawTypes::Time> &xvalues,
                                                              const std::vector<SpectrumRawTypes::Intensity> &intensities)
{
    return fillEIXIntensities(allXValues, xvalues, intensities);
}
