# PC-6308 library-size tests

Read proof.md for the theoretical results and the interpretation of the data. Run the following command with Python 3.8 or newer and the standard library.

    python3 verify.py

The files amplitudes.csv and rounded.csv are the finite example and its proposed eigenvalue brackets. In the first file each row gives case, replicate and 18 nonnegative integer amplitudes to be divided by 10^7. Each consecutive block of 128 rows is one ensemble. The second file has a row for each ensemble with lower endpoints in units of 10^−8. Add one unit for the upper endpoint. The checker constructs the 18 by 18 Gram moment from all rows of each case and verifies both endpoints by exact inertia counts. It checks that the two possible tail endpoints give the same rank at the tolerances used. Scanning m through 18 suffices because the feature dimension is 18 and larger m can yield at most a lower bound of one member.

The calculation uses an integer symmetric fraction-free elimination. A zero leading minor would make verification fail explicitly. The signed successive determinant ratios give the inertia by congruence to the diagonal factor. The rank certificates concern the supplied finite amplitudes. The example uses only energy-based features and cannot identify a true relative periodic orbit.

Run `sh verify.sh` to reproduce the numerical checks. The reference output is in check_output.txt.

Text and data under CC BY 4.0. Code under Apache-2.0.
