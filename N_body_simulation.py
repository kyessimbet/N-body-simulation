"""
This program simulates the classical dynamics of N gravitating particles using the velocity Verlet algorithm.

- Starting data (masses, positions, velocities) are read from an input file initial.dat, which are first created with random_initial_data.py.
- The simulation runs from t = 0 to t = 5 with a small time step of 0.001.
- At each step, the program prints:

- the step number
- the current time
- the total energy of the system
- the relative change in energy (to check stability).
- When the run finishes, the final state of all particles (mass, position, velocity) is saved to final.dat in the same format as the input file.


Author: Kamilya Yessimbet

"""




#!/usr/bin/env python3
import numpy as np

# --- Parameters ---
ti = 0.0
tf = 5.0
dt = 0.001
q = int((tf - ti) / dt) + 1  # number of time points

# --- I/O helpers ---
def read_init(filename):

    with open(filename, "r") as f:
        header = f.readline()
        rows = [line.strip().split() for line in f if line.strip()]
    k = len(rows)
    m = np.zeros(k)
    r0 = np.zeros((k, 3))
    v0 = np.zeros((k, 3))
    for i, row in enumerate(rows):
        # row: j, m, x, y, z, vx, vy, vz
        # index j ignored (we assume 1..N order)
        m[i] = float(row[1])
        r0[i, 0] = float(row[2])
        r0[i, 1] = float(row[3])
        r0[i, 2] = float(row[4])
        v0[i, 0] = float(row[5])
        v0[i, 1] = float(row[6])
        v0[i, 2] = float(row[7])
    return m, r0, v0, header

def write_final(filename, m, r, v, header=""):
    with open(filename, "w") as f:
        f.write(header if header else "# final.dat\n")
        for i in range(len(m)):
            f.write(f"{i+1} {m[i]:.10e} "
                    f"{r[i,0]:.10e} {r[i,1]:.10e} {r[i,2]:.10e} "
                    f"{v[i,0]:.10e} {v[i,1]:.10e} {v[i,2]:.10e}\n")

#  gravitational pair potential U_ij = -m_i m_j / |r_i - r_j|, G=1 ---
def compute_forces(m, r):
    """
    Returns forces F of shape (N,3), O(N^2).
    """
    k = len(m)
    F = np.zeros_like(r)
    # pairwise contributions
    for i in range(k):
        for j in range(k):
            if i == j:
                continue
            dr = r[j] - r[i]
            r2 = np.dot(dr, dr)
            # avoid singularity
            if r2 == 0.0:
                continue
            inv_r = 1.0 / np.sqrt(r2)
            fmag_over_r = (m[i] * m[j]) / r2  # equals m_i m_j / r^2
            F[i] += fmag_over_r * (dr * inv_r)  # direction along r_hat
    return F

def total_energy(m, r, v):
    """
    E = K + U, with K = 0.5 Σ m v^2, U = Σ_{i<j} -m_i m_j / |r_i - r_j|
    """
    K = 0.5 * np.sum(m * np.sum(v*v, axis=1))
    U = 0.0
    k = len(m)
    for i in range(k):
        for j in range(i+1, k):
            dr = r[j] - r[i]
            rij = np.sqrt(np.dot(dr, dr))
            if rij == 0.0:
                continue
            U += -(m[i] * m[j]) / rij
    return K + U

# velocity Verlet
def run():
    m, r, v, header = read_init("initial.dat")
    k = len(m)

    # initial forces and energy
    F = compute_forces(m, r)
    E_prev = total_energy(m, r, v)

    # time loop
    t = ti
    for step in range(q-1):
        # v_{n+1/2} = v_n + (1/2) * F_n * dt / m
        v_half = v + 0.5 * (F / m[:, None]) * dt

        # r_{n+1} = r_n + v_{n+1/2} * dt
        r = r + v_half * dt

        # F_{n+1}
        F_new = compute_forces(m, r)

        # v_{n+1} = v_{n+1/2} + (1/2) * F_{n+1} * dt / m
        v = v_half + 0.5 * (F_new / m[:, None]) * dt

        # energy and reporting
        E = total_energy(m, r, v)
        rel = (E - E_prev) / E_prev if E_prev != 0 else 0.0
        print(step+1, (step+1)*dt, E, rel)
        E_prev = E
        F = F_new
        t += dt



    # final output
    write_final("final.dat", m, r, v, header=header)

if __name__ == "__main__":
    run()
