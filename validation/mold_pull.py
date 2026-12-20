"""Sample straight opening with the plug removed. Positive overlap flags a lock."""

import sys

import cadquery as cq


def check(path):
    prop, top, bottom, _ = cq.importers.importStep(path).solids().vals()
    locked = False
    for half in (top, bottom):
        direction = 1 if half.Center().y > 0 else -1
        for distance in (2, 6):
            shift = distance * direction
            overlap = half.translate((0, shift, 0)).intersect(prop)
            if not overlap.isValid():
                print(f"Y {shift:+} mm, inconclusive intersection")
                locked = True
                continue
            for solid in overlap.Solids():
                if solid.Volume() > 0.01:
                    locked = True
                    print(
                        f"Y {shift:+} mm, overlap {solid.Volume():.3f} mm³ at {solid.Center()}"
                    )
    if locked:
        raise SystemExit("Straight pull failed or inconclusive")
    print("No interference at sampled offsets. Full release not verified.")


if __name__ == "__main__":
    check(sys.argv[1])
