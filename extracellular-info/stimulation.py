# Stimulation classes

# ---------------------------------------------------------
# NEURON setup

from neuron import h
import numpy as np

# ---------------------------------------------------------
# EField helper/convenience class

class EField:

    def __init__(self, E=[0, 0, 0]):
        self.set_field(E=E)

    def __str__(self):
        return f'[EField] Ex = {self.Ex}, Ey = {self.Ey}, Ez = {self.Ez}, |E| = {self.magnitude}'

    def set_field(self, E):
        self.E = E
        self.Ex = E[0]
        self.Ey = E[1]
        self.Ez = E[2]
        self.magnitude = (E[0]**2 + E[1]**2 + E[2]**2)**0.5

    def normalize(self):
        if self.magnitude == 0: return
        E_normalized = [
            self.Ex / self.magnitude,
            self.Ey / self.magnitude,
            self.Ez / self.magnitude
        ]
        self.set_field(E=E_normalized)

# ---------------------------------------------------------
# Stimulus waveforms

class RectangularPulse:

    def __init__(self, delay=0.0, duration=0.1, scale=1):
        # Pulse parameters
        self.delay = delay
        self.duration = duration
        self.scale = scale

        # NEURON Vectors (initialize once)
        self.stim_scale = h.Vector(6)
        self.stim_time = h.Vector(6)

        # Update vectors
        self.set_stim(delay=delay, duration=duration, scale=scale)

    def __str__(self):
        return f'[RectangularPulse] delay = {self.delay}, duration = {self.duration}, scale = {self.scale}'

    def set_stim(self, delay=None, duration=None, scale=None):
        # Update parameters only if provided; else use previous values / defaults
        delay = self.delay if delay is None else delay
        duration = self.duration if duration is None else duration
        scale = self.scale if scale is None else scale

        # Build NEURON Vectors to be attached to a Cell

        # Stimulation vector
        self.stim_scale.x[0] = 0
        self.stim_scale.x[1] = 0
        self.stim_scale.x[2] = scale
        self.stim_scale.x[3] = scale
        self.stim_scale.x[4] = 0
        self.stim_scale.x[5] = 0

        # Time vector
        self.stim_time.x[0] = 0
        self.stim_time.x[1] = delay
        self.stim_time.x[2] = delay
        self.stim_time.x[3] = delay + duration
        self.stim_time.x[4] = delay + duration
        self.stim_time.x[5] = delay + duration + 1

class SinusoidalPulse:

    def __init__(self, delay=0.0, duration=0.1, freq=100, dt=0.025):
        # Pulse parameters
        self.delay = delay
        self.duration = duration
        self.freq = freq

        self.dt = dt

        # NEURON Vectors 
        self.stim_scale = h.Vector()
        self.stim_time = h.Vector()

        # Update vectors
        self.set_stim(delay=delay, duration=duration, freq=freq, dt=dt)

    def set_stim(self, delay=None, duration=None, freq=None, dt=None):
        # Update parameters only if provided; else use previous values / defaults
        delay = self.delay if delay is None else delay
        duration = self.duration if duration is None else duration
        freq = self.freq if freq is None else freq
        dt = self.dt if dt is None else dt

        # Vector length
        n = int(duration/dt) + 1

        # Resize Vectors
        self.stim_time.resize(n)
        self.stim_scale.resize(n)

        # Angular frequency (rad/ms)
        omega = 2 * np.pi * freq / 1000.0

        # Set Vector values
        for i in range(n):
            t = i*dt
            self.stim_time.x[i] = t
            if delay <= t <= delay+duration:
                self.stim_scale.x[i] = np.cos(omega*t)
            else:
                self.stim_scale.x[i] = 0.0