# Equal circles in a square, n = 1025–10000

MATLAB code that builds and checks packings of n equal circles in a unit square
for n = 1025 to 10000.

- Dataset (coordinates and certificates): https://doi.org/10.5281/zenodo.24519050
- Data license: CC BY 4.0. Code license: MIT.

## Results
The Zenodo record contains 210 packings with coordinates (16 decimals) and
210 exact rational certificates:

- 206 packings improve on the Packomania envelope. The envelope is the smallest
  side listed for any count greater than or equal to n.
- 4 packings are first entries (n = 9997, 9998, 9999, 10000).

Every radius is a proven lower bound. No optimality is claimed.

## Method
A stretched hexagonal row pattern ("family E"), built in closed form for every n,
with no per-instance optimisation.

## What is in this repository
- `circ_cert.m`: builds the best row pattern for each n, compares it with
  the Packomania values and the envelope, and writes `circ_results.csv`.
- `export_records.m`: selects the records from `circ_results.csv`, writes one
  coordinate file per n and `submission_summary.csv`, and re-reads every written file
  to check it in double precision with zero tolerance.

The coordinate files and the exact rational certificates are not duplicated here.
They are in the Zenodo record.

## Usage
1. Download `radius.txt` from Packomania and place it in this folder.
   It is not redistributed here.
2. Run `circ_cert` in MATLAB.
3. Run `export_records`.

## Verification
- Numerical check: the radius is shrunk by a relative 1e-11, coordinates are written
  with 16 decimals, and the written files are re-read and re-checked.
- Exact check: described in the Zenodo record (integer arithmetic on the written decimals).

## AI assistance
An AI assistant helped draft code and text under the author's direction.
The method, design decisions, validation and all runs are the author's.

## Citation
Karimi, M. (2026). Equal circles in a square, n=1025-10000: 210 exact-certified
packings (206 improvements over the Packomania envelope, 4 first entries) [Dataset].
Zenodo. https://doi.org/10.5281/zenodo.24519050

## Third-party data
Packomania `radius.txt` is not included. Only derived comparison columns are used.
