"""Modal time-integration verification against an exact semidiscrete mode.

The exact modal time history verifies integration of the discretized matrix pencil.
The continuum frequency provides a separate spatial benchmark.
"""
from pathlib import Path
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from timoshenko_mixed import Beam, solve_dynamic
from timoshenko_mixed.analytical import simply_supported_timoshenko_frequency
from timoshenko_mixed.modal import first_mixed_mode

OUT=Path(__file__).resolve().parents[1]/'results'
(OUT/'figures').mkdir(parents=True,exist_ok=True)
(OUT/'data').mkdir(parents=True,exist_ok=True)
beam=Beam()
n_nodes=9
omega,shape=first_mixed_mode(beam,n_nodes)
initial=.001*shape

sol1=solve_dynamic(n_nodes,boundary='pinned-pinned',point_force=0,distributed_intensity=0,
                   initial_dofs=initial,integrator='source-three-level',dt=.001,t_end=.08)
sol2=solve_dynamic(n_nodes,boundary='pinned-pinned',point_force=0,distributed_intensity=0,
                   initial_dofs=initial,integrator='newmark-average',dt=.001,t_end=.08)
exact=initial[2*(n_nodes//2)]*np.cos(omega*sol1.times)
fig,ax=plt.subplots(figsize=(9,4.8))
ax.plot(sol1.times,1000*exact,label=f'Exact semidiscrete mode ({omega/(2*np.pi):.2f} Hz)')
ax.plot(sol1.times,1000*sol1.midpoint_deflection(),label='2017 weighted-residual scheme')
ax.plot(sol2.times,1000*sol2.midpoint_deflection(),label='Newmark average acceleration',ls='--')
ax.grid(alpha=.3);ax.legend()
ax.set(xlabel='Time (s)',ylabel='Midspan deflection (mm)',
       title='Free vibration of the first discretized mode | numerical damping audit')
fig.tight_layout()
fig.savefig(OUT/'figures'/'modal_time_integration_verification.png',dpi=180)
plt.close(fig)

freq=[]
for n in (5,7,9,13,17,25,41,65):
 omega_n,_=first_mixed_mode(beam,n)
 freq.append((n,omega_n/(2*np.pi)))
ref_freq=(np.pi**2 / beam.length**2) * np.sqrt(beam.EI/(beam.density*beam.area)) / (2*np.pi)
timoshenko_freq=simply_supported_timoshenko_frequency(beam)
fig,ax=plt.subplots(figsize=(8,4.5))
ax.plot([e[0] for e in freq],[e[1] for e in freq],'-o',label='Mixed FEM, first mode')
ax.axhline(ref_freq,ls=':',label='Euler–Bernoulli approximation')
ax.axhline(timoshenko_freq,ls='--',color='black',label='Timoshenko continuum frequency')
ax.set(xlabel='Number of FE nodes',ylabel='Frequency (Hz)',title='Simply-supported beam | first natural-frequency convergence')
ax.grid(alpha=.3);ax.legend();fig.tight_layout()
fig.savefig(OUT/'figures'/'first_frequency_mesh_convergence.png',dpi=180)
plt.close(fig)
with (OUT/'data'/'natural_frequency_mesh.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['n_nodes','first_fem_frequency_hz','EB_reference_hz','timoshenko_reference_hz','signed_relative_timoshenko_error'])
 for n,fr in freq:w.writerow([n,f'{fr:.10f}',f'{ref_freq:.10f}',f'{timoshenko_freq:.10f}',(fr-timoshenko_freq)/timoshenko_freq])
print(f'Mixed FE first modal frequency (n=9): {omega/(2*np.pi):.6f} Hz')
print(f'Euler-Bernoulli slender beam estimate: {ref_freq:.6f} Hz')
print(f'Timoshenko continuum bending frequency: {timoshenko_freq:.6f} Hz')
print('Wrote figures and frequency CSV.')
