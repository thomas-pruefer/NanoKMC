"""Recreate selected Figure 11(a) or Figure 12 readings from published plots.

Coordinates are in the embedded images in the authors' preprint (top-left
origin). Only Python's standard library is needed; see METHODS_LITERATURE.md.
"""
import argparse
import csv
import sys


# Circle, square and diamond centres from separately identifiable branches.
CENTRES = {
    16: [(270, 870), (291, 870), (320, 870)],
    32: [(219, 796), (239, 743), (257, 708), (321, 675), (513, 668), (860, 667)],
    64: [(213, 814), (271, 682), (367, 514), (560, 362), (945, 137),
         (1137, 63), (1330, 35), (1599, 24)],
}


def figure11a(out):
    out.writerow(["L", "target_mcs", "ell_approx", "ell_low", "ell_high",
                  "x_px", "y_px", "mcs_reading_half_width"])
    for L, points in CENTRES.items():
        for x, y in points:
            mcs = int(round(1500000 * (x - 174.5) / 1444.0, -3))
            length = round((1313.5 - y) / 41.0, 1)
            out.writerow([L, mcs, f"{length:.1f}", f"{length - .15:.2f}",
                          f"{length + .15:.2f}", x, y, 3000])


def figure12(out):
    # Centres of the solid middle trace, excluding the dashed horizontal guide.
    pixels = [(436, 749), (586, 833), (737, 772), (812, 921),
              (888, 714), (1038, 725), (1188, 732)]
    out.writerow(["L", "ell_shift", "inv_shift_length", "alpha_approx", "alpha_low",
                  "alpha_high", "x_px", "y_px", "inv_length_reading_half_width"])
    for x, y in pixels:
        inv_length = .4 * (x - 135) / (1338 - 135)
        alpha = round(.6 - .4 * (y - 25.0) / (1193.0 - 25.0), 3)
        out.writerow([64, 2.5, f"{inv_length:.3f}", f"{alpha:.3f}", f"{alpha - .005:.3f}",
                      f"{alpha + .005:.3f}", x, y, .001])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=["11a", "12"])
    choice = parser.parse_args().panel
    writer = csv.writer(sys.stdout, lineterminator="\n")
    (figure11a if choice == "11a" else figure12)(writer)
