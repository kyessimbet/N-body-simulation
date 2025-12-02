"""
generates random initial condition that prepares initial.dat for gravitational N‑body simulations.


Author: Kamilya Yessimbet
"""


import numpy as np

def write_fortran_style_init(filename="init.dat", N=20, seed=123):
    """

    Format:
    # particle      mass              x                       y                       z                       vx                      vy                      vz
        1  0.1365280929759857E-02  0.9291551770518930E+00 ...
    """
    rng = np.random.default_rng(seed)

    with open(filename, "w") as f:
        f.write("# particle      mass              x                       y                       z                       vx                      vy                      vz\n")
        for i in range(1, N+1):
            mass = rng.uniform(5e-3, 2e-2)
            pos = rng.uniform(-1.0, 1.0, size=3)
            vel = rng.uniform(-1.0, 1.0, size=3)

            # Fortran-style scientific notation with E±xx
            f.write(f"{i:5d}  "
                    f"{mass: .16E}  "
                    f"{pos[0]: .16E} {pos[1]: .16E} {pos[2]: .16E}  "
                    f"{vel[0]: .16E} {vel[1]: .16E} {vel[2]: .16E}\n")

    print(f" Wrote {N} particles to {filename} ")


write_fortran_style_init("initial.dat", N=20)
