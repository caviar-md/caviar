#!/usr/bin/env python3
"""1D WHAM for umbrella windows on the methane-methane distance (along x).

  python3 wham.py --skip 0.2 window*/o_pull.txt          CAVIAR (pull_restraint)
  python3 wham.py umbrella*_pullx.xvg                    GROMACS production files

--skip is the fraction of each file discarded as equilibration. The second
column of the output is the PMF in kcal/mol, the third its statistical error
(standard error over 4 consecutive blocks of every window).
The distance is restrained to a line (y, z of the methanes restrained), as in
the simulations here, so no 4 pi r^2 correction is applied.
"""
import argparse
import numpy as np

K = 10.0                    # pull spring, kJ/mol/A^2 (1000 kJ/mol/nm^2)


def read(path, skip):
    """returns (window centre, samples), in A"""
    rows = [l.split() for l in open(path) if l.strip() and l[0] not in "#@"]
    if path.endswith(".xvg"):       # time, coordinate (nm); start = first value
        x = np.array([r[1] for r in rows], float) * 10
        centre = x[0]
    else:                           # step, distance, target (A)
        x = np.array([r[1] for r in rows], float)
        centre = float(rows[0][2])
    return centre, x[int(skip * len(x)):]


def wham(centres, samples, edges, kT):
    mid = 0.5 * (edges[1:] + edges[:-1])
    hist = np.array([np.histogram(s, edges)[0] for s in samples], float)
    n = hist.sum(1)
    bias = np.exp(-0.5 * K * (mid - np.array(centres)[:, None])**2 / kT)
    f = np.ones(len(samples))       # exp(F_i / kT)
    total = hist.sum(0)
    for _ in range(100000):
        p = total / ((n * f) @ bias)
        new = 1.0 / (bias @ p)
        new /= new[0]
        done = np.abs(np.log(new / f)).max() < 1e-7
        f = new
        if done:
            break
    with np.errstate(divide="ignore"):
        return mid, -kT * np.log(p) / 4.184


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("files", nargs="+")
    a.add_argument("--skip", type=float, default=0.0)
    a.add_argument("--temperature", type=float, default=298.0)
    a.add_argument("--bin", type=float, default=0.1, help="A")
    a.add_argument("-o", "--output", default="pmf.dat")
    o = a.parse_args()
    kT = o.temperature * 0.0083144626
    data = sorted((read(f, o.skip) for f in o.files), key=lambda d: d[0])
    centres = [c for c, _ in data]
    samples = [s for _, s in data]
    for c, s in data:
        print(f"window centre {c:6.3f}   mean {s.mean():6.3f}   std {s.std():.3f}   samples {len(s)}")
    for i in range(len(data) - 1):
        if centres[i + 1] - centres[i] > samples[i].std() + samples[i + 1].std():
            print(f"WARNING: poor overlap between windows at {centres[i]:.2f} and {centres[i+1]:.2f} A")
    edges = np.arange(min(s.min() for s in samples), max(s.max() for s in samples) + o.bin, o.bin)
    mid, pmf = wham(centres, samples, edges, kT)
    blocks = []
    for b in range(4):
        part = [np.array_split(s, 4)[b] for s in samples]
        blocks.append(wham(centres, part, edges, kT)[1])
    blocks = np.array(blocks)
    good = np.isfinite(pmf) & np.isfinite(blocks).all(0)
    mid, pmf, blocks = mid[good], pmf[good], blocks[:, good]
    zero = (mid > 7) & (mid < 10) if ((mid > 7) & (mid < 10)).any() else slice(None)
    pmf = pmf - pmf[zero].mean()
    blocks = blocks - blocks[:, zero].mean(1)[:, None]
    error = blocks.std(0, ddof=1) / 2
    np.savetxt(o.output, np.c_[mid, pmf, error], fmt="%.4f", header="distance(A)  PMF(kcal/mol)  error")
    print(f"written {o.output}")


if __name__ == "__main__":
    main()
