'''
This script runs a simulation with/without applied E-field and saves the results
for comparison using wrapper-xtra-compare.py.

E-field is uniform, constant, active for entire simulation (i.e., DC).

Only the soma voltage of each cell is recorded and saved.

'''

from neuron import h
h.load_file('stdrun.hoc')

from cell import Cell, SynapseConstructor
from stimulation import EField, RectangularPulse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import time

# ---------------------------------------------------------
# Output data file (user-specified)

output_file = 'output_test_batch_on.csv'

# ---------------------------------------------------------
# Simulation details (user-specified)

# Simulation
tstop = 50 # ms
vinit = -65 # mV
dt = 0.025 # ms
degC = 34 # Temperature (degrees Celsius)

# Cells
swcs = [
    'W:/synapse_data_nm/SWC/SWC_downloads_version_1300/SWC_L5/864691135640672571.swc',
    'W:/synapse_data_nm/SWC/SWC_downloads_version_1300/SWC_L5/864691135993429185.swc',
    'W:/synapse_data_nm/SWC/SWC_downloads_version_1300/SWC_L5/864691136025333561.swc'
]

# Synaptic connectivity file
connectivity = 'connectivity/L5_all.csv'

# E-field components
Ex = 0
Ey = 1
Ez = 0

# E-field pulse
pulse_delay = 0 # ms
pulse_duration = tstop # ms
pulse_scale = -500

# Current clamp
clamp_delay = 0 # ms
clamp_duration = 1 # ms
clamp_amp = 1 # nA

# ---------------------------------------------------------
# Set up and run simulation

h.dt = dt
h.celsius = degC

cells = []
for swc in swcs:
    cell = Cell(swc, nseg_reduction_factor=1)
    field = EField(E=[Ex, Ey, Ez])
    pulse = RectangularPulse(
        delay=pulse_delay, 
        duration=pulse_duration, 
        scale=pulse_scale
    )

    cell.compute_extracellular_potential(field.E)
    cell.attach_stim(pulse)

    cells.append(cell)

# Synapses
sc = SynapseConstructor()
sc.insert_synapses(connectivity)

ic = h.IClamp(cells[0].soma[0](0.5))
ic.delay = clamp_delay
ic.dur = clamp_duration
ic.amp = clamp_amp

# Recording variables
v_soma_vecs = [h.Vector().record(cell.soma[0](0.5)._ref_v) for cell in cells]
t_vec = h.Vector().record(h._ref_t)

# Run simulation
print('Running simulation...')
start = time.time()
h.finitialize(vinit)
h.continuerun(tstop)
print(f'Simulation complete ({time.time()-start:.1f} seconds).')

# ---------------------------------------------------------
# Save results for comparison using a separate script

# Convert to numpy
v_somas = [np.asarray(vec).copy() for vec in v_soma_vecs]
t = np.asarray(t_vec).copy()

# Generate output DataFrame
output_df = pd.DataFrame({
    't': t,
    **{f'{str(cell)}': v for cell, v in zip(cells, v_somas)}
})
print(f'Output size: {output_df.shape}')

# Save results
print('Saving results...')
start = time.time()
output_df.to_csv(output_file, index=False)
print(f'Results saved to {output_file} ({time.time()-start:.1f} seconds).')