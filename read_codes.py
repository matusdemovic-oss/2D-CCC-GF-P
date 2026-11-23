"""Read, reconstruct and optionally verify 2D CCC datasets.

Requires Python 3.10+ and NumPy. Code numbers are 1-based; pool IDs are 0-based.
"""

import argparse
import json
from pathlib import Path

import numpy as np


class Dataset:
    def __init__(self, folder):
        self.folder = Path(folder)
        self.meta = json.loads((self.folder / "metadata.json").read_text(encoding="utf-8"))
        if self.meta.get("format") != 1:
            raise ValueError("Unsupported metadata format")
        self.p = int(self.meta["field"])
        self.n = int(self.meta["N"])

        parts = []
        for entry in self.meta["pool"]:
            with np.load(self.folder / entry["file"], allow_pickle=False) as archive:
                part = archive["matrices"]
            if part.ndim != 3 or len(part) != entry["rows"]:
                raise ValueError(f"Invalid pool chunk: {entry['file']}")
            parts.append(part)
        self.pool = np.concatenate(parts, axis=0)
        if len(self.pool) != self.meta["pool_size"]:
            raise ValueError("Incomplete matrix pool")

    def describe(self):
        h, w = self.pool.shape[1:]
        lines = [
            f"Dataset: {self.folder.name}",
            f"Field: GF({self.p}) | N={self.n} | Matrix: {h}x{w}",
            f"Matrix pool: {len(self.pool):,} matrices",
            "Available CCCs:",
        ]
        for m in sorted(self.meta["codes"], key=int):
            lines.append(f"  M={m}: {self.meta['counts'][m]:,} codes")
        return "\n".join(lines)

    def get(self, m, number):
        """Return (matrix IDs, reconstructed matrices) for one 1-based code number."""
        key = str(m)
        if key not in self.meta["codes"]:
            raise ValueError(f"M={m} is not present; available: {', '.join(self.meta['codes'])}")
        if not 1 <= number <= self.meta["counts"][key]:
            raise ValueError(f"Code number must be 1..{self.meta['counts'][key]} for M={m}")

        offset = 0
        for entry in self.meta["codes"][key]:
            next_offset = offset + entry["rows"]
            if number <= next_offset:
                with np.load(self.folder / entry["file"], allow_pickle=False) as archive:
                    batch = archive["codes"]
                if batch.shape != (entry["rows"], m, self.n):
                    raise ValueError(f"Invalid code chunk: {entry['file']}")
                ids = batch[number - offset - 1]
                if np.any(ids >= len(self.pool)):
                    raise ValueError("Code contains an invalid matrix ID")
                return ids, self.pool[ids]
            offset = next_offset
        raise ValueError("Incomplete code dataset")


def ac_peaks(code, p):
    a = code.astype(np.int64, copy=False)
    return (np.sum(a * a, axis=(1, 2, 3), dtype=np.int64) % p).tolist()


def verify(code, p):
    """Verify summed aperiodic 2D AC/CC modulo p, with a nonzero common AC peak."""
    m, _, h, w = code.shape
    a = code.astype(np.int64, copy=False)

    def corr(i, j, dy, dx):
        y0, y1 = max(0, -dy), min(h, h - dy)
        x0, x1 = max(0, -dx), min(w, w - dx)
        value = np.sum(
            a[i, :, y0:y1, x0:x1] * a[j, :, y0 + dy:y1 + dy, x0 + dx:x1 + dx],
            dtype=np.int64,
        )
        return int(value % p)

    shifts = [(dy, dx) for dy in range(1 - h, h) for dx in range(1 - w, w)]
    peaks = ac_peaks(code, p)
    if len(set(peaks)) != 1 or peaks[0] == 0:
        return False, f"AC origin peaks must be equal and nonzero: {peaks}"
    for i in range(m):
        for dy, dx in shifts:
            if (dy, dx) != (0, 0) and (value := corr(i, i, dy, dx)):
                return False, f"AC fails: set {i + 1}, shift ({dy}, {dx}), value {value}"
    for i in range(m):
        for j in range(i + 1, m):
            for dy, dx in shifts:
                if value := corr(i, j, dy, dx):
                    return False, f"CC fails: sets {i + 1}/{j + 1}, shift ({dy}, {dx}), value {value}"
    return True, f"PASS (aperiodic AC and CC modulo {p})"


def format_code(dataset, m, number, ids, code, status):
    _, n, h, w = code.shape
    lines = [
        f"Dataset: {dataset.folder.name}",
        f"Code number: {number} (1-based)",
        f"Field: GF({dataset.p}) | M={m} | N={n} | Matrix size: {h}x{w}",
        f"Matrix IDs: {ids.tolist()} (0-based pool indices)",
        f"AC origin peaks (mod {dataset.p}): {ac_peaks(code, dataset.p)}",
        f"Verification: {status}",
        "",
    ]
    for i in range(m):
        lines.append(f"Set {i + 1}:")
        for j in range(n):
            lines.append(f"  Matrix {j + 1} (pool ID {int(ids[i, j])}):")
            for row in code[i, j]:
                lines.append("    " + " ".join(str(int(value)) for value in row))
            lines.append("")
    return "\n".join(lines).rstrip()


def main():
    parser = argparse.ArgumentParser(description="Read and verify 2D CCCs")
    parser.add_argument("dataset", type=Path, help="Directory containing metadata.json")
    parser.add_argument("--info", action="store_true", help="Show dataset parameters and counts")
    parser.add_argument("--m", type=int, help="Number of complementary sets")
    parser.add_argument("--index", type=int, nargs="+", default=[1], help="1-based code numbers (default: 1)")
    parser.add_argument("--verify", action="store_true", help="Check aperiodic AC/CC modulo p")
    parser.add_argument("--txt", type=Path, help="Save selected codes as readable UTF-8 text")
    parser.add_argument("--npy", type=Path, help="Save one selected code as a full NumPy array")
    args = parser.parse_args()

    dataset = Dataset(args.dataset)
    if args.info:
        print(dataset.describe())
        if args.m is None:
            return
    if args.m is None:
        parser.error("--m is required unless using --info alone")
    if args.npy and len(args.index) != 1:
        parser.error("--npy requires exactly one selected --index")

    sections = []
    failures = 0
    for number in args.index:
        ids, code = dataset.get(args.m, number)
        if args.verify:
            ok, status = verify(code, dataset.p)
            failures += not ok
        else:
            status = "NOT RUN (use --verify)"
        sections.append(format_code(dataset, args.m, number, ids, code, status))
        if args.npy:
            args.npy.parent.mkdir(parents=True, exist_ok=True)
            np.save(args.npy, code)
            print(f"Saved NumPy code: {args.npy}")

    output = "\n\n" + ("=" * 60) + "\n\n"
    report = output.join(sections) + "\n"
    if args.txt:
        args.txt.parent.mkdir(parents=True, exist_ok=True)
        args.txt.write_text(report, encoding="utf-8")
        print(f"Saved {len(sections)} code(s) to {args.txt}")
        if args.verify:
            print(f"Verification: {len(sections) - failures} passed, {failures} failed")
    else:
        print(report, end="")
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
