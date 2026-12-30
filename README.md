# The pentagon radius in a fractional Jung problem

Paper: [main.pdf](paper/main.pdf)

Zenodo: [doi:10.5281/zenodo.24765851](https://doi.org/10.5281/zenodo.24765851) (all versions).

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Source and PDF of the paper of the same title, with the certificate and the programs that check it.

For n points in the plane of diameter at most 1, let N_n(r) be the largest k such that every such set has k points in
some closed disk of radius r. Bezdek and Henderschedt showed N_n(r) <= ceil(2n/3) for r < 1/sqrt(3). Let
g = 1/(2 cos(pi/10)) = 0.52573... be the circumradius of the regular pentagon of diameter 1. The paper proves that
N_n(r) = ceil(2n/3) for every n if and only if g <= r < 1/sqrt(3). The main step is that every planar set of diameter
at most 1 is covered twice by three disks of radius g; part of the proof is a finite certificate checked in exact
rational arithmetic. Below g, N_n(r) <= ceil(3n/5), with equality for g - 7*10^-6 <= r < g, by a stability theorem for
the pentagon.

## Layout

- `paper/main.tex`, `paper/main.pdf` - the paper (built with tectonic).
- `code/sector_proof.json` - the certificate of Section 4 (integer data only).
- `code/verify_sectors.py` - the independent checker; it prints the counts quoted in Section 4.
- `code/certify_sectors.py` - the program that produced the certificate; floating point is used only to propose
  centers and directions.
- `code/check_constants.py` - the 29 decimal inequalities of Sections 3 and 6, checked with Python fractions.
- `code/*_output.txt` - the output of the two checkers.
- `CREDITS.md` - which earlier result is used where.
- `SHA256SUMS` - checksums of the files above.

## Running the checks

Python 3 and its standard library are enough.

    cd code
    python3 verify_sectors.py          # about four seconds
    python3 check_constants.py
    python3 certify_sectors.py --save sector_proof.json   # regenerates the same certificate, byte for byte

`sha256sum -c SHA256SUMS` from the top folder checks the files.
