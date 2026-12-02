#ifndef NPSAT_URF_STREAMLINE_READER_H
#define NPSAT_URF_STREAMLINE_READER_H

#include "my_structures.h"

#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <istream>
#include <sstream>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

struct StreamlineTerminations {
    std::uint64_t records = 0;
    std::set<std::pair<std::uint64_t, std::uint64_t>> pairs;

    void add(std::uint64_t eid, std::uint64_t sid) {
        ++records;
        pairs.emplace(eid, sid);
    }
};

inline std::uint64_t streamlineId(const double value) {
    return static_cast<std::uint64_t>(std::llround(value));
}

inline int parseEndReasonToken(const std::string& token) {
    char* endPtr = NULL;
    const long value = std::strtol(token.c_str(), &endPtr, 10);
    if (endPtr != token.c_str() && *endPtr == '\0') {
        return static_cast<int>(value);
    }
    return parseExitReason(token);
}

inline void writeDiscardedStreamline(std::ofstream& discardFile,
                                     const StreamlineTrajectory& trajectory,
                                     const std::string& reason) {
    discardFile << static_cast<unsigned long long>(trajectory.Eid) << ", "
                << static_cast<unsigned long long>(trajectory.Sid) << ", "
                << trajectory.samples.size() << ", "
                << (trajectory.has_termination ? 1 : 0) << ", "
                << static_cast<unsigned long long>(trajectory.termination_pid) << ", "
                << trajectory.end_reason << ", "
                << reason << std::endl;
}

inline void appendSampleOrDiscard(StreamlineTrajectory& trajectory,
                                  const StreamlinePoint& sample,
                                  std::ofstream& discardFile) {
    if (!trajectory.samples.empty() &&
        (trajectory.Eid != sample.Eid || trajectory.Sid != sample.Sid)) {
        writeDiscardedStreamline(discardFile, trajectory, "eid_sid_changed_before_termination");
        trajectory.clear();
    }

    if (trajectory.samples.empty()) {
        trajectory.Eid = sample.Eid;
        trajectory.Sid = sample.Sid;
    }

    trajectory.samples.push_back(sample);
}

inline bool completeTrajectory(StreamlineTrajectory& trajectory,
                               const std::uint64_t terminationPid,
                               const std::uint64_t Eid,
                               const std::uint64_t Sid,
                               const int endReason,
                               std::ofstream& discardFile) {
    if (trajectory.samples.empty()) {
        trajectory.Eid = Eid;
        trajectory.Sid = Sid;
        trajectory.termination_pid = terminationPid;
        trajectory.end_reason = endReason;
        trajectory.has_termination = true;
        writeDiscardedStreamline(discardFile, trajectory, "termination_without_samples");
        trajectory.clear();
        return false;
    }

    if (trajectory.Eid != Eid || trajectory.Sid != Sid) {
        writeDiscardedStreamline(discardFile, trajectory, "termination_eid_sid_mismatch");
        trajectory.clear();
        return false;
    }

    trajectory.termination_pid = terminationPid;
    trajectory.end_reason = endReason;
    trajectory.has_termination = true;
    return true;
}

inline bool readNextAsciiStreamline(std::istream& in,
                                    StreamlineTrajectory& trajectory,
                                    std::ofstream& discardFile,
                                    StreamlineTerminations& terminations) {
    trajectory.clear();

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }

        std::istringstream inp(line);
        double marker = 0.0;
        if (!(inp >> marker)) {
            continue;
        }

        if (marker == -1.0) {
            double terminationPid = 0.0;
            double Eid = 0.0;
            double Sid = 0.0;
            std::string endReason;
            if (!(inp >> terminationPid >> Eid >> Sid >> endReason)) {
                writeDiscardedStreamline(discardFile, trajectory, "malformed_termination_record");
                trajectory.clear();
                continue;
            }
            terminations.add(streamlineId(Eid), streamlineId(Sid));
            if (completeTrajectory(trajectory, streamlineId(terminationPid), streamlineId(Eid),
                                   streamlineId(Sid), parseEndReasonToken(endReason),
                                   discardFile)) {
                return true;
            }
            continue;
        }

        if (marker == -9.0) {
            double Eid = 0.0;
            double Sid = 0.0;
            std::string endReason;
            if (!(inp >> Eid >> Sid >> endReason)) {
                writeDiscardedStreamline(discardFile, trajectory, "malformed_legacy_termination_record");
                trajectory.clear();
                continue;
            }
            terminations.add(streamlineId(Eid), streamlineId(Sid));

            const std::uint64_t terminationPid = trajectory.samples.empty()
                                                 ? 0
                                                 : trajectory.samples.back().pid;
            if (completeTrajectory(trajectory, terminationPid, streamlineId(Eid),
                                   streamlineId(Sid), parseExitReason(endReason),
                                   discardFile)) {
                return true;
            }
            continue;
        }

        StreamlinePoint sample;
        double Eid = 0.0;
        double Sid = 0.0;
        sample.pid = streamlineId(marker);
        if (!(inp >> Eid >> Sid >> sample.x >> sample.y >> sample.z >> sample.vmag)) {
            writeDiscardedStreamline(discardFile, trajectory, "malformed_sample_record");
            trajectory.clear();
            continue;
        }
        sample.Eid = streamlineId(Eid);
        sample.Sid = streamlineId(Sid);
        appendSampleOrDiscard(trajectory, sample, discardFile);
    }

    if (!trajectory.samples.empty()) {
        writeDiscardedStreamline(discardFile, trajectory, "end_of_file_before_termination");
        trajectory.clear();
    }

    return false;
}

class BinaryStreamlineReader {
public:
    BinaryStreamlineReader(const std::string& filename, const URFoptions& opt, int mpiRank)
        : filename(filename), maxAttempts(opt.binaryReadMaxAttempts),
          delaySeconds(opt.binaryReadRetryDelaySeconds), mpiRank(mpiRank) {}

    void open() {
        for (int attempt = 1; ; ++attempt) {
            input.clear();
            input.open(filename.c_str(), std::ios::binary | std::ios::ate);
            if (input) {
                fileBytes = input.tellg();
                if (fileBytes >= 0 && input.seekg(0)) {
                    return;
                }
                input.close();
            }
            retry(attempt, "Cannot open or measure binary trajectory");
        }
    }

    std::streamoff size() const { return fileBytes; }
    std::streamoff position() const { return offset; }

    bool readRow(std::array<double, 7>& row) {
        const std::streamsize rowBytes = row.size() * sizeof(double);
        bool partialRow = false;
        for (int attempt = 1; ; ++attempt) {
            if (input) {
                if (input.read(reinterpret_cast<char*>(row.data()), rowBytes)) {
                    offset += rowBytes;
                    return true;
                }
                partialRow = partialRow || input.gcount() > 0;
                if (!input.bad() && input.eof() && !partialRow && offset >= fileBytes) {
                    return false;
                }
            }

            // Reopen at the failed record so parsed rows and their outputs are kept.
            if (input.is_open()) {
                input.close();
            }
            retry(attempt, "Cannot read complete binary trajectory record");
            input.clear();
            input.open(filename.c_str(), std::ios::binary);
            if (input) {
                input.seekg(offset);
            }
        }
    }

private:
    void retry(int attempt, const std::string& reason) const {
        const std::string message = reason + " in " + filename +
            " at byte " + std::to_string(offset) + " (attempt " +
            std::to_string(attempt) + "/" + std::to_string(maxAttempts) + ")";
        if (attempt == maxAttempts) {
            throw std::runtime_error(message);
        }
        std::cerr << "MPI rank " << mpiRank << ": " << message
                  << ", retrying in " << delaySeconds << " second(s)" << std::endl;
        std::this_thread::sleep_for(std::chrono::seconds(delaySeconds));
    }

    std::string filename;
    int maxAttempts;
    int delaySeconds;
    int mpiRank;
    std::ifstream input;
    std::streamoff fileBytes = 0;
    std::streamoff offset = 0;
};

inline bool readNextBinaryStreamline(BinaryStreamlineReader& input,
                                     StreamlineTrajectory& trajectory,
                                     std::ofstream& discardFile,
                                     StreamlineTerminations& terminations) {
    trajectory.clear();

    std::array<double, 7> row;
    while (input.readRow(row)) {
        if (row[0] == -1.0) {
            terminations.add(streamlineId(row[2]), streamlineId(row[3]));
            if (completeTrajectory(trajectory, streamlineId(row[1]), streamlineId(row[2]),
                                   streamlineId(row[3]), static_cast<int>(std::llround(row[4])),
                                   discardFile)) {
                return true;
            }
            continue;
        }

        if (row[0] < 0.0) {
            throw std::runtime_error("Unexpected binary trajectory marker " +
                                     std::to_string(row[0]) + " at byte " +
                                     std::to_string(input.position() -
                                                    static_cast<std::streamoff>(row.size() * sizeof(double))) +
                                     " (binary termination marker is -1)");
        }
        StreamlinePoint sample;
        sample.pid = streamlineId(row[0]);
        sample.Eid = streamlineId(row[1]);
        sample.Sid = streamlineId(row[2]);
        sample.x = row[3];
        sample.y = row[4];
        sample.z = row[5];
        sample.vmag = row[6];
        appendSampleOrDiscard(trajectory, sample, discardFile);
    }

    if (!trajectory.samples.empty()) {
        writeDiscardedStreamline(discardFile, trajectory, "end_of_file_before_termination");
        trajectory.clear();
    }

    return false;
}

#endif //NPSAT_URF_STREAMLINE_READER_H
