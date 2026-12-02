"""Count Ichnos gathered binary terminations with Python 3.5 or newer."""

import argparse
import os
import struct
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", help="Directory containing the gathered binaries")
    parser.add_argument("--iterations", type=int, default=126)
    parser.add_argument("--expected", type=int, help="Expected global unique pair count")
    args = parser.parse_args()
    if args.iterations < 1:
        parser.error("--iterations must be positive")

    record = struct.Struct("<7d")
    all_pairs = set()
    total = 0
    legacy_markers = 0
    issues = []
    print("Scanning {} gathered files in {}".format(args.iterations, args.folder),
          flush=True)

    for iteration in range(args.iterations):
        name = "c2vsim_gather_rank_0000_iter_{:04d}.bin".format(iteration)
        path = os.path.join(args.folder, name)
        pairs = set()
        count = 0
        legacy_count = 0
        last_marker = None
        try:
            with open(path, "rb") as stream:
                while True:
                    block = stream.read(record.size * 100000)
                    if not block:
                        break
                    trailing = len(block) % record.size
                    if trailing:
                        issues.append("{}: {} trailing bytes in a partial record"
                                      .format(name, trailing))
                        block = block[:-trailing]
                    for row in record.iter_unpack(block):
                        last_marker = row[0]
                        if last_marker == -1.0:
                            pairs.add((row[2], row[3]))
                            count += 1
                        elif last_marker == -9.0:
                            legacy_count += 1
            if last_marker != -1.0:
                issues.append("{}: empty or missing final binary termination".format(name))
        except OSError as error:
            issues.append("{}: {}".format(name, error))

        all_pairs.update(pairs)
        total += count
        legacy_markers += legacy_count
        print("Iteration {:04d}: {:,} unique pairs, {:,} terminations (-1), "
              "{:,} unexpected -9 markers".format(iteration, len(pairs), count,
                                                  legacy_count), flush=True)

    print("Termination records (-1): {:,}".format(total))
    print("Unique (Eid, Sid) pairs:   {:,}".format(len(all_pairs)))
    print("Duplicate terminations:   {:,}".format(total - len(all_pairs)))
    print("Unexpected -9 markers:    {:,}".format(legacy_markers))
    if total != len(all_pairs):
        issues.append("Duplicate termination pairs were found")
    if legacy_markers:
        issues.append("Found -9 in the binary marker field, which expects -1 for terminations")
    if args.expected is not None and len(all_pairs) != args.expected:
        issues.append("Expected {:,} unique pairs, found {:,}"
                      .format(args.expected, len(all_pairs)))
    for issue in issues:
        print("WARNING: {}".format(issue), file=sys.stderr)
    return 1 if issues else 0


if __name__ == "__main__":
    sys.exit(main())
