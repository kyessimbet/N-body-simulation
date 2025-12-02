This program simulates the classical dynamics of N gravitating particles using the velocity Verlet algorithm.

Starting data (masses, positions, velocities) are read from an input file, initial.dat, which was first created with random_initial_data.py.
The simulation runs from t = 0 to t = 5 with a small time step of 0.001.

 At each step, the program prints:

- the step number
- the current time
- the total energy of the system
- the relative change in energy (to check stability).
- When the run finishes, the final state of all particles (mass, position, velocity) is saved to final.dat in the same format as the input file.

Author: Kamilya Yessimbet
