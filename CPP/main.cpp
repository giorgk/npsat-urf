#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <mpi.h>

#include "my_structures.h"
#include "NPSAT_URF_main.h"
#include "streamline_reader.h"
#include "streamline_simplification.h"

void writeOutputHeader(std::ofstream& ofile, const URFoptions& opt) {
    ofile << "Eid, Sid, ER, p_cdsX, p_cdsY, p_cdsZ, v_cds, p_lndX, p_lndY, Len";
    for (int i = opt.por.startValue; i <= opt.por.endValue; i = i + opt.por.interval) {
        ofile << ", Age" << i << ", mean" << i << ", std" << i << ", err" << i;
        if (opt.calcDecay) {
            ofile << ", meanDc" << i << ", stdDc" << i << ", ScaleDc" << i << ", errDc" << i;
        }
        if (opt.calcDiff) {
            ofile << ", meanDf" << i << ", stdDf" << i << ", ScaleDf" << i << ", errDf" << i;
        }
        if (i > 200) {
            break;
        }
    }
    ofile << std::endl;
}

bool shouldFitEndReason(const int endReason, const URFoptions& opt) {
    for (unsigned int i = 0; i < opt.er_to_run.size(); ++i) {
        if (opt.er_to_run[i] < 0 || opt.er_to_run[i] == endReason) {
            return true;
        }
    }
    return false;
}

std::string buildArrayInputFilename(const URFoptions& opt,
                                    const int rankId,
                                    const int iterId) {
    return opt.prefixInput +
           "rank_" +
           num2Padstr(rankId, opt.paddingZeros) +
           "_iter_" +
           num2Padstr(iterId, opt.iterPaddingZeros) +
           "." + opt.suffixInput;
}

bool buildStreamlineSegments(const StreamlineTrajectory& trajectory,
                             const URFoptions& opt,
                             std::vector<segInfo>& strmlnSeg,
                             double& streamlineLength,
                             double& pCdsX,
                             double& pCdsY,
                             double& pCdsZ,
                             double& pLndX,
                             double& pLndY) {
    if (trajectory.samples.size() < 2) {
        return false;
    }

    strmlnSeg.clear();
    streamlineLength = 0.0;
    double leftOverLen = 0.0;

    pCdsX = trajectory.samples.front().x;
    pCdsY = trajectory.samples.front().y;
    pCdsZ = trajectory.samples.front().z;
    pLndX = trajectory.samples.back().x;
    pLndY = trajectory.samples.back().y;

    for (unsigned int i = 1; i < trajectory.samples.size(); ++i) {
        const StreamlinePoint& a = trajectory.samples[i - 1];
        const StreamlinePoint& b = trajectory.samples[i];
        const double dx = b.x - a.x;
        const double dy = b.y - a.y;
        const double dz = b.z - a.z;
        const double segLen = std::sqrt(dx*dx + dy*dy + dz*dz) + leftOverLen;

        if (segLen < opt.minElemSize) {
            leftOverLen = leftOverLen + segLen;
        }
        else if (segLen > opt.maxElemSize) {
            const double nSplits = std::ceil(segLen / opt.maxElemSize);
            const int inSplits = static_cast<int>(nSplits);
            const double lenSplit = segLen / nSplits;
            for (int j = 0; j < inSplits; ++j) {
                strmlnSeg.emplace_back(b.vmag, lenSplit);
                streamlineLength = streamlineLength + lenSplit;
            }
            leftOverLen = 0.0;
        }
        else {
            strmlnSeg.emplace_back(b.vmag, segLen);
            streamlineLength = streamlineLength + segLen;
            leftOverLen = 0.0;
        }
    }

    if (!strmlnSeg.empty()) {
        strmlnSeg[strmlnSeg.size() - 1].l = strmlnSeg[strmlnSeg.size() - 1].l + leftOverLen;
        streamlineLength = streamlineLength + leftOverLen;
    }

    return !strmlnSeg.empty();
}

bool processCompleteStreamline(const StreamlineTrajectory& trajectory,
                               URFoptions& opt,
                               std::ofstream& ofile,
                               std::ofstream& discardFile,
                               int& cntStrml,
                               std::chrono::steady_clock::time_point& beginTime,
                               double& totalStreamlineSeconds,
                               double& maxStreamlineSeconds) {
    std::vector<segInfo> strmlnSeg;
    double streamlineLength = 0.0;
    double pLndX = 0.0;
    double pLndY = 0.0;
    double pCdsX = 0.0;
    double pCdsY = 0.0;
    double pCdsZ = 0.0;

    if (!buildStreamlineSegments(trajectory, opt, strmlnSeg, streamlineLength,
                                 pCdsX, pCdsY, pCdsZ, pLndX, pLndY)) {
        writeDiscardedStreamline(discardFile, trajectory, "not_enough_samples");
        return false;
    }

    FittedParam fp;
    ofile << static_cast<unsigned long long>(trajectory.Eid) << ", "
          << static_cast<unsigned long long>(trajectory.Sid) << ", "
          << trajectory.end_reason << ", "
          << std::setprecision(2) << std::fixed
          << pCdsX << ", " << pCdsY << ", " << pCdsZ << ", "
          << std::setprecision(5) << strmlnSeg[0].v << ", "
          << std::setprecision(2) << pLndX << ", " << pLndY << ", "
          << streamlineLength << ", ";

    for (int i = opt.por.startValue; i <= opt.por.endValue; i = i + opt.por.interval) {
        const double velMult = static_cast<double>(i) / 10.0;
        fp.reset();
        if (shouldFitEndReason(trajectory.end_reason, opt)) {
            NPSATurf(strmlnSeg, streamlineLength, velMult, opt, fp);
        }
        else {
            fp.setVal(0.0);
        }

        ofile << std::setprecision(2) << std::fixed << fp.Age
              << std::setprecision(6) << std::scientific
              << ", " << fp.urf.m << ", " << fp.urf.s << ", " << fp.urf.err;
        if (opt.calcDecay) {
            ofile << ", " << fp.Decay.m << ", " << fp.Decay.s << ", "
                  << fp.Decay.sc << ", " << fp.Decay.err;
        }
        if (opt.calcDiff) {
            ofile << ", " << fp.Diff.m << ", " << fp.Diff.s << ", "
                  << fp.Diff.sc << ", " << fp.Diff.err;
        }
        if (i != opt.por.endValue) {
            ofile << ", ";
        }
    }
    ofile << std::endl;
    if (!ofile) {
        throw std::runtime_error("URF row write failed for Eid " +
                                 std::to_string(trajectory.Eid) + ", Sid " +
                                 std::to_string(trajectory.Sid));
    }
    ++cntStrml;

    const std::chrono::steady_clock::time_point endTime2 = std::chrono::steady_clock::now();
    const double streamlineSeconds =
        std::chrono::duration_cast<std::chrono::microseconds>(endTime2 - beginTime).count()/1000000.0;
    totalStreamlineSeconds += streamlineSeconds;
    if (streamlineSeconds > maxStreamlineSeconds) {
        maxStreamlineSeconds = streamlineSeconds;
    }

    beginTime = std::chrono::steady_clock::now();
    return true;
}

struct OutputFiles {
    std::ofstream result;
    std::ofstream discard;
    std::ofstream simplified;
    std::string resultFilename;
    std::string simplifiedFilename;
    std::string simplifiedVtkFilename;
};

std::string buildOutputBase(const std::string& prefix,
                            const int mpiRank,
                            const int partId) {
    std::string base = prefix + "_rank_" + std::to_string(mpiRank);
    if (partId > 0) {
        base += "_" + std::to_string(partId);
    }
    return base;
}

bool openOutputFiles(const URFoptions& opt,
                     const int mpiRank,
                     const int partId,
                     OutputFiles& files) {
    files.resultFilename = buildOutputBase(opt.prefixOutput, mpiRank, partId) + ".dat";
    const std::string discardFilename = buildOutputBase(opt.prefixDiscard, mpiRank, partId) + ".dat";
    files.simplifiedFilename = buildOutputBase(opt.prefixSimplified, mpiRank, partId) + ".dat";
    files.simplifiedVtkFilename = buildOutputBase(opt.prefixSimplified, mpiRank, partId) + ".vtk";

    files.result.open(files.resultFilename.c_str());
    if (!files.result.good()) {
        std::cerr << "MPI rank " << mpiRank << ": can't open output file "
                  << files.resultFilename << std::endl;
        return false;
    }
    writeOutputHeader(files.result, opt);

    files.discard.open(discardFilename.c_str());
    if (!files.discard.good()) {
        std::cerr << "MPI rank " << mpiRank << ": can't open discard file "
                  << discardFilename << std::endl;
        return false;
    }
    files.discard << "Eid, Sid, samples, has_termination, termination_pid, ER, reason" << std::endl;

    if (opt.simplifyStreamline) {
        files.simplified.open(files.simplifiedFilename.c_str());
        if (!files.simplified.good()) {
            std::cerr << "MPI rank " << mpiRank << ": can't open simplified file "
                      << files.simplifiedFilename << std::endl;
            return false;
        }
        files.simplified << "Eid,Sid,x,y,z,v,a" << std::endl;
    }
    return true;
}

bool closeOutputFiles(const URFoptions& opt,
                      const int mpiRank,
                      OutputFiles& files) {
    files.result.close();
    files.discard.close();
    if (opt.simplifyStreamline) {
        files.simplified.close();
    }
    if (!files.result || !files.discard || (opt.simplifyStreamline && !files.simplified)) {
        std::cerr << "MPI rank " << mpiRank << ": output stream failed during write or close"
                  << " (URF file " << files.resultFilename << ")" << std::endl;
        return false;
    }
    if (opt.writeSimplifiedVtk &&
        !writeSimplifiedStreamlinesVtk(files.simplifiedFilename,
                                       files.simplifiedVtkFilename)) {
        std::cerr << "MPI rank " << mpiRank << ": can't write simplified VTK file "
                  << files.simplifiedVtkFilename << std::endl;
        return false;
    }
    return true;
}

bool processInputFile(const int workId,
                      URFoptions& opt,
                      OutputFiles& files,
                      const int mpiRank,
                      int& streamlineCount,
                      double& totalStreamlineSeconds,
                      double& maxStreamlineSeconds) {
    const int inputRankId = workId % opt.nproc;
    const int iterId = workId / opt.nproc;
    const std::string filename = buildArrayInputFilename(opt, inputRankId, iterId);

    const bool binary = opt.fileType.compare("npsat_bin") == 0;
    int nextFilePercent = opt.progressPercent;
    int cntStrml = 0;
    std::uint64_t accepted = 0;
    std::uint64_t segmentRejected = 0;
    std::uint64_t fitted = 0;
    StreamlineTerminations terminations;
    bool success = true;
    StreamlineTrajectory trajectory;
    try {
        std::ifstream datafile;
        BinaryStreamlineReader binaryFile(filename, opt, mpiRank);
        std::streamoff fileBytes;
        if (binary) {
            binaryFile.open();
            fileBytes = binaryFile.size();
        }
        else {
            datafile.open(filename.c_str());
            if (!datafile) {
                throw std::runtime_error("Cannot open input file " + filename);
            }
            // Measure separately so a failed size query cannot disturb the reader.
            std::ifstream sizeFile(filename.c_str(), std::ios::binary | std::ios::ate);
            fileBytes = sizeFile.tellg();
        }
        std::chrono::steady_clock::time_point beginTime = std::chrono::steady_clock::now();
        while (true) {
            bool found = false;
            if (binary) {
                found = readNextBinaryStreamline(binaryFile, trajectory, files.discard, terminations);
            }
            else {
                found = readNextAsciiStreamline(datafile, trajectory, files.discard, terminations);
            }
            if (!found) {
                break;
            }
            ++accepted;
            writeSimplifiedStreamline(trajectory, opt, files.simplified, files.discard);
            if (processCompleteStreamline(trajectory, opt, files.result, files.discard,
                                          cntStrml, beginTime, totalStreamlineSeconds,
                                          maxStreamlineSeconds)) {
                if (shouldFitEndReason(trajectory.end_reason, opt)) {
                    ++fitted;
                }
            }
            else {
                ++segmentRejected;
            }
            if (fileBytes > 0) {
                const std::streamoff position = binary ? binaryFile.position() :
                    static_cast<std::streamoff>(datafile.tellg());
                // Reserve 100% for successfully reaching the end of the file.
                const int percent = position < 0 ? 0 : std::min(99,
                    static_cast<int>(100.0L * position / fileBytes));
                if (percent >= nextFilePercent) {
                    std::cout << "MPI rank " << mpiRank << " | work " << workId
                              << " | input " << filename << " | file progress "
                              << percent << "% (bytes) | streamlines " << cntStrml
                              << std::endl;
                    nextFilePercent = std::min(100,
                        (percent / opt.progressPercent + 1) * opt.progressPercent);
                }
            }
        }
        if (!binary && !datafile.eof()) {
            throw std::runtime_error("ASCII trajectory read failed");
        }
        files.result.flush();
        files.discard.flush();
        if (!files.result || !files.discard) {
            throw std::runtime_error("URF or discard output write failed");
        }
    }
    catch (const std::exception& e) {
        std::cerr << "MPI rank " << mpiRank << ", work " << workId
                  << " | iteration " << iterId << " | output " << files.resultFilename
                  << ": " << e.what() << std::endl;
        success = false;
    }
    const std::uint64_t duplicates = terminations.records - terminations.pairs.size();
    const std::uint64_t readerRejected = terminations.records - accepted;
    const std::uint64_t accounted = readerRejected + segmentRejected + cntStrml;
    success = success && duplicates == 0 && accounted == terminations.pairs.size();
    std::ostringstream summary;
    summary << "MPI rank " << mpiRank << " | iteration " << iterId
            << " | input rank " << inputRankId << " | output " << files.resultFilename
            << " | termination records " << terminations.records
            << " | unique Eid/Sid " << terminations.pairs.size()
            << " | duplicate terminations " << duplicates
            << " | rejected by reader " << readerRejected
            << " | rejected during segment construction " << segmentRejected
            << " | URF rows written " << cntStrml
            << " | accounted termination records " << accounted
            << " | terminations without a recorded outcome " << terminations.records - accounted
            << " | rows with fit attempted " << fitted
            << " | rows skipped by ER filter " << cntStrml - fitted
            << " | status " << (success ? "complete" : "failed") << '\n';
    std::cout << summary.str() << std::flush;
    streamlineCount = cntStrml;
    if (success) {
        std::cout << "MPI rank " << mpiRank << " | work " << workId
                  << " | input " << filename << " | file progress 100% (bytes)"
                  << " | streamlines " << cntStrml << std::endl;
    }
    return success;
}

void reportProgress(const std::vector<long long>& rankCompletedFiles,
                    const std::vector<long long>& rankStreamlines,
                    const std::vector<double>& rankTotalSeconds,
                    const std::vector<double>& rankMaxSeconds,
                    const int total,
                    const int interval,
                    int& nextPercent) {
    long long completed = 0;
    long long streamlines = 0;
    double averageOfRankAverages = 0.0;
    double maximumStreamlineSeconds = 0.0;
    int ranksWithStreamlines = 0;
    for (unsigned int i = 0; i < rankCompletedFiles.size(); ++i) {
        completed += rankCompletedFiles[i];
        streamlines += rankStreamlines[i];
        if (rankStreamlines[i] > 0) {
            averageOfRankAverages += rankTotalSeconds[i] / rankStreamlines[i];
            ++ranksWithStreamlines;
        }
        if (rankMaxSeconds[i] > maximumStreamlineSeconds) {
            maximumStreamlineSeconds = rankMaxSeconds[i];
        }
    }
    if (ranksWithStreamlines > 0) {
        averageOfRankAverages /= ranksWithStreamlines;
    }

    const int percent = static_cast<int>((100LL * completed) / total);
    if (nextPercent <= 100 && percent >= nextPercent) {
        std::cout << "Progress " << percent << "% | files " << completed
                  << "/" << total << " | streamlines " << streamlines
                  << " | avg streamline " << std::setprecision(6) << std::fixed
                  << averageOfRankAverages << " s | max streamline "
                  << maximumStreamlineSeconds << " s" << std::endl;
        if (percent == 100) {
            nextPercent = 101;
        }
        else {
            nextPercent = std::min(100, (percent / interval + 1) * interval);
        }
    }
}

int main(int argc, char *argv[]) {
    MPI_Init(&argc, &argv);
    int mpiRank = 0;
    int mpiSize = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpiRank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpiSize);

    if (argc != 2) {
        if (mpiRank == 0) {
            std::cout << "Usage: NPSAT_URF <options_file> or NPSAT_URF -v" << std::endl;
        }
        MPI_Finalize();
        return 1;
    }

    const std::string inputArg(argv[1]);
    if (inputArg.compare("-v") == 0) {
        if (mpiRank == 0) {
            std::cout << "version 2.0.1" << std::endl;
        }
        MPI_Finalize();
        return 0;
    }

    URFoptions opt;
    int localValid = readOptionFile(inputArg, opt) ? 1 : 0;
    if (localValid && (opt.nproc <= 0 || opt.niter <= 0 ||
                       opt.outputFilesPerPart < 0 ||
                       opt.progressPercent < 1 || opt.progressPercent > 100 ||
                       opt.nproc > std::numeric_limits<int>::max() / opt.niter)) {
        if (mpiRank == 0) {
            std::cerr << "Invalid options: nproc and niter must be positive, "
                      << "output_files_per_part must be nonnegative, and "
                      << "progress_percent must be between 1 and 100." << std::endl;
        }
        localValid = 0;
    }
    if (localValid && opt.fileType.compare("npsat_ascii") != 0 &&
        opt.fileType.compare("npsat_bin") != 0) {
        if (mpiRank == 0) {
            std::cerr << "Unsupported file_type: " << opt.fileType << std::endl;
        }
        localValid = 0;
    }

    int allValid = 0;
    MPI_Allreduce(&localValid, &allValid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (!allValid) {
        MPI_Finalize();
        return 1;
    }

    const int totalFiles = opt.nproc * opt.niter;
    if (mpiRank == 0) {
        std::cout << "Starting " << totalFiles << " input files on " << mpiSize
                  << " MPI processes; progress interval " << opt.progressPercent
                  << "%" << std::endl;
    }

    const std::chrono::steady_clock::time_point beginTime = std::chrono::steady_clock::now();
    const int progressTag = 101;
    int completed = 0;
    int nextPercent = opt.progressPercent;
    int localFailures = 0;
    long long localCompletedFiles = 0;
    long long localStreamlines = 0;
    double localTotalStreamlineSeconds = 0.0;
    double localMaxStreamlineSeconds = 0.0;
    std::vector<long long> rankCompletedFiles(mpiSize, 0);
    std::vector<long long> rankStreamlines(mpiSize, 0);
    std::vector<double> rankTotalSeconds(mpiSize, 0.0);
    std::vector<double> rankMaxSeconds(mpiSize, 0.0);
    int filesInPart = 0;
    int partId = 0;
    bool outputOpen = false;
    OutputFiles outputs;

    for (int workId = mpiRank; workId < totalFiles; workId += mpiSize) {
        if (!outputOpen || (opt.outputFilesPerPart > 0 &&
                            filesInPart == opt.outputFilesPerPart)) {
            if (outputOpen && !closeOutputFiles(opt, mpiRank, outputs)) {
                ++localFailures;
            }
            if (outputOpen) {
                ++partId;
            }
            outputs = OutputFiles();
            outputOpen = openOutputFiles(opt, mpiRank, partId, outputs);
            filesInPart = 0;
        }

        int fileStreamlines = 0;
        double fileTotalStreamlineSeconds = 0.0;
        double fileMaxStreamlineSeconds = 0.0;
        bool success = outputOpen &&
            processInputFile(workId, opt, outputs, mpiRank, fileStreamlines,
                             fileTotalStreamlineSeconds, fileMaxStreamlineSeconds);
        if (!success) {
            ++localFailures;
        }
        ++filesInPart;
        ++localCompletedFiles;
        localStreamlines += fileStreamlines;
        localTotalStreamlineSeconds += fileTotalStreamlineSeconds;
        if (fileMaxStreamlineSeconds > localMaxStreamlineSeconds) {
            localMaxStreamlineSeconds = fileMaxStreamlineSeconds;
        }

        double progressMessage[4];
        progressMessage[0] = static_cast<double>(localCompletedFiles);
        progressMessage[1] = static_cast<double>(localStreamlines);
        progressMessage[2] = localTotalStreamlineSeconds;
        progressMessage[3] = localMaxStreamlineSeconds;
        if (mpiRank == 0) {
            ++completed;
            rankCompletedFiles[0] = localCompletedFiles;
            rankStreamlines[0] = localStreamlines;
            rankTotalSeconds[0] = localTotalStreamlineSeconds;
            rankMaxSeconds[0] = localMaxStreamlineSeconds;
            int messageWaiting = 0;
            MPI_Status messageStatus;
            do {
                MPI_Iprobe(MPI_ANY_SOURCE, progressTag, MPI_COMM_WORLD,
                           &messageWaiting, &messageStatus);
                if (messageWaiting) {
                    double workerProgress[4];
                    MPI_Recv(workerProgress, 4, MPI_DOUBLE, messageStatus.MPI_SOURCE,
                             progressTag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    const int source = messageStatus.MPI_SOURCE;
                    rankCompletedFiles[source] = static_cast<long long>(workerProgress[0]);
                    rankStreamlines[source] = static_cast<long long>(workerProgress[1]);
                    rankTotalSeconds[source] = workerProgress[2];
                    rankMaxSeconds[source] = workerProgress[3];
                    ++completed;
                }
            } while (messageWaiting);
            reportProgress(rankCompletedFiles, rankStreamlines, rankTotalSeconds,
                           rankMaxSeconds, totalFiles, opt.progressPercent,
                           nextPercent);
        }
        else {
            MPI_Send(progressMessage, 4, MPI_DOUBLE, 0, progressTag,
                     MPI_COMM_WORLD);
        }
    }

    if (outputOpen && !closeOutputFiles(opt, mpiRank, outputs)) {
        ++localFailures;
    }

    if (mpiRank == 0) {
        while (completed < totalFiles) {
            double workerProgress[4];
            MPI_Status messageStatus;
            MPI_Recv(workerProgress, 4, MPI_DOUBLE, MPI_ANY_SOURCE, progressTag,
                     MPI_COMM_WORLD, &messageStatus);
            const int source = messageStatus.MPI_SOURCE;
            rankCompletedFiles[source] = static_cast<long long>(workerProgress[0]);
            rankStreamlines[source] = static_cast<long long>(workerProgress[1]);
            rankTotalSeconds[source] = workerProgress[2];
            rankMaxSeconds[source] = workerProgress[3];
            ++completed;
            reportProgress(rankCompletedFiles, rankStreamlines, rankTotalSeconds,
                           rankMaxSeconds, totalFiles, opt.progressPercent,
                           nextPercent);
        }
    }

    int totalFailures = 0;
    MPI_Reduce(&localFailures, &totalFailures, 1, MPI_INT, MPI_SUM, 0,
               MPI_COMM_WORLD);

    if (mpiRank == 0) {
        const std::chrono::steady_clock::time_point endTime = std::chrono::steady_clock::now();
        std::cout << "Done in "
                  << std::chrono::duration_cast<std::chrono::microseconds>(endTime - beginTime).count()/1000000.0/60.0
                  << " minutes with " << totalFailures << " failure(s)" << std::endl;
    }

    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
