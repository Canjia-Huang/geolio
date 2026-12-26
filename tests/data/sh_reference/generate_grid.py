"""Write the rotated grid in the input format of the 2016 example."""
import itertools
import numpy as np

axis = np.array([1., 3., 2.]) / np.sqrt(14.)
x, y, z = axis
c = np.cos(.48)
skew = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
rotation = c * np.eye(3) + (1 - c) * np.outer(axis, axis) + np.sin(.48) * skew

with open("grid.tet", "w") as out:
    print("27 vertices\n48 tets", file=out)
    for i in range(27):
        point = [i % 3 - 1, i // 3 % 3 - 1, i // 9 - 1]
        print(*(rotation @ point), file=out)
    for origin in [0, 1, 3, 4, 9, 10, 12, 13]:
        for i, j, k in itertools.permutations([1, 3, 9]):
            a, b = origin + i, origin + i + j
            if j != (1 if i == 9 else 3 * i):
                a, b = b, a
            print(4, origin, a, b, origin + 13, file=out)
