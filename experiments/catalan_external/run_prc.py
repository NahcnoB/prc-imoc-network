#!/usr/bin/env python3
"""Çatalan hydraulic PRC reproduction from Selek et al. (2004), DOI 10.1139/l03-071.

The original crossed-trapezoidal PRC Pipe/Schur equations are imported unchanged.
Measured gate and frequency prescribe the turbine boundary; measured pressure is
not accepted by this program. No runner-map normalization or transient fitting.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import math
import time

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
BASE = Path(__file__).resolve().parents[2] / 'core'
SOURCE = BASE / 'benchmarks/trollheim_hydraulic_validation.py'
spec = importlib.util.spec_from_file_location('original_prc_catalan', SOURCE)
prc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prc)
prc.G = G = 9.81
CODE_BYTES = Path(__file__).read_bytes()


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_columns(path, names):
    data = np.genfromtxt(path, delimiter=',', names=True, encoding='utf-8')
    data = np.atleast_1d(data)
    return np.column_stack([np.asarray(data[name], dtype=float) for name in names])


class Darcy:
    def __init__(self, diameters, factors):
        d = np.asarray(diameters, dtype=float)
        self.gamma = np.asarray(factors, dtype=float) / (2*d*(np.pi*d*d/4))

    def source(self, q):
        return self.gamma*q*np.abs(q), 2*self.gamma*np.abs(q)

    def inverse(self, b, halfdt):
        q = 2*b/(1+np.sqrt(1+4*halfdt*self.gamma*np.abs(b)))
        return q, 1/(1+2*halfdt*self.gamma*np.abs(q))


class Boundary:
    def __init__(self, gate_path, frequency_path, hold=False, edge_hold_max=0.):
        self.gate = read_columns(gate_path, ['time_s', 'gate_percent'])
        self.frequency = read_columns(frequency_path, ['time_s', 'frequency_hz'])
        self.hold = hold
        self.edge_hold_max = edge_hold_max
        self.edge_uses = {}
        for name, data in [('gate', self.gate), ('frequency', self.frequency)]:
            if len(data) < 2 or not np.all(np.isfinite(data)) or np.any(np.diff(data[:, 0]) <= 0):
                raise ValueError(f'{name}: finite, strictly increasing times required')
            if data[0, 0] > edge_hold_max+1e-9:
                raise ValueError(f'{name}: initial time beyond explicit edge-hold tolerance')
        if np.min(self.gate[:, 1]) < -1e-9 or np.max(self.gate[:, 1]) > 100:
            raise ValueError('Gate values outside [0,100] percent')
        if self.gate[-1, 1] > 1e-9:
            raise ValueError('Gate input must reach physical zero before zero-gate continuation')
        self.closed_time = float(self.gate[-1, 0])

    def interpolate(self, name, data, t):
        edge = 'before_first' if t < data[0, 0] else 'after_last' if t > data[-1, 0] else None
        if edge:
            endpoint = data[0, 0] if edge == 'before_first' else data[-1, 0]
            gap = abs(t-endpoint)
            if gap > self.edge_hold_max+1e-9:
                raise ValueError(f'{name}: t={t:g} exceeds explicit {self.edge_hold_max:g}s edge-hold allowance')
            key = name+'_'+edge
            record = self.edge_uses.setdefault(key, {'input_endpoint_s': float(endpoint),
                'evaluation_time_min_s': float(t), 'evaluation_time_max_s': float(t), 'max_gap_s': 0.})
            record['evaluation_time_min_s'] = min(record['evaluation_time_min_s'], float(t))
            record['evaluation_time_max_s'] = max(record['evaluation_time_max_s'], float(t))
            record['max_gap_s'] = max(record['max_gap_s'], float(gap))
        return float(np.interp(t, data[:, 0], data[:, 1]))

    def values(self, t):
        t = 0. if self.hold else t
        if t >= self.closed_time:
            # A closed turbine has Q=0 independently of the unobserved shaft speed.
            # NaN is deliberate: no extrapolated frequency is passed as a measurement.
            return 0., math.nan
        gate = self.interpolate('gate', self.gate, t)
        if gate <= 1e-12:
            return 0., math.nan
        return gate, self.interpolate('frequency', self.frequency, t)


class RunnerMap:
    def __init__(self, path):
        data = read_columns(path, ['gate_angle_deg', 'n11', 'Q11'])
        if not np.all(np.isfinite(data)):
            raise ValueError('Nonfinite runner data')
        self.gates = np.unique(data[:, 0])
        self.curves = []
        for gate in self.gates:
            xy = data[data[:, 0] == gate, 1:]
            xy = xy[np.argsort(xy[:, 0])]
            if len(xy) < 2 or np.any(np.diff(xy[:, 0]) <= 0):
                raise ValueError('Each curve needs at least two strictly ordered n11 values')
            self.curves.append(xy)
        if self.gates[0] != 0 or np.max(abs(self.curves[0][:, 1])) > 1e-12:
            raise ValueError('An explicit Q11=0 closed-gate constraint is required')
        self.min_seen = math.inf
        self.max_seen = -math.inf
        self.calls = 0

    @staticmethod
    def curve_value(curve, n11):
        if n11 < curve[0, 0]-1e-9 or n11 > curve[-1, 0]+1e-9:
            raise ValueError(f'n11={n11:g} outside digitized map [{curve[0,0]:g},{curve[-1,0]:g}]')
        j = int(np.clip(np.searchsorted(curve[:, 0], n11, side='right')-1, 0, len(curve)-2))
        slope = (curve[j+1, 1]-curve[j, 1])/(curve[j+1, 0]-curve[j, 0])
        return curve[j, 1]+slope*(n11-curve[j, 0]), slope

    def value(self, n11, angle, track=False):
        if angle < 0 or angle > self.gates[-1]:
            raise ValueError('Gate angle outside digitized map')
        if angle == 0:
            return 0., 0.
        j = int(np.clip(np.searchsorted(self.gates, angle, side='right')-1, 0, len(self.gates)-2))
        w = (angle-self.gates[j])/(self.gates[j+1]-self.gates[j])
        q0, d0 = self.curve_value(self.curves[j], n11)
        q1, d1 = self.curve_value(self.curves[j+1], n11)
        if track:
            self.calls += 1
            self.min_seen = min(self.min_seen, n11)
            self.max_seen = max(self.max_seen, n11)
        return (1-w)*q0+w*q1, (1-w)*d0+w*d1


class Plant:
    def __init__(self, dt, dx, inputs, pipe_path, boundary, mapping, initial_flow):
        self.dt = dt
        self.t = 0.
        self.steps = 0
        self.inputs = inputs
        self.boundary = boundary
        self.mapping = mapping
        self.Dr = float(inputs['runner_diameter_m'])
        self.Hres = float(inputs['reservoir_head_m'])
        self.Htail = float(inputs['tailwater_head_m'])
        self.z = float(inputs['turbine_upstream_elevation_m'])
        self.entrance_K = float(inputs['entrance_minor_loss_K'])
        self.poles = float(inputs['generator_pole_pairs'])
        self.angle_per_percent = float(inputs['initial_gate_angle_degrees'])/float(inputs['initial_gate_percent_full'])
        data = read_columns(pipe_path, ['pipe', 'diameter_m', 'length_m', 'wave_speed_m_s', 'darcy_friction'])
        self.geos = data
        self.A0 = np.pi*data[0, 1]**2/4
        self.At = np.pi*data[-1, 1]**2/4
        gate, frequency = boundary.values(0.)

        def steady(q):
            h = self.heads_at_flow(q)
            hn = h[-1]+q*q/(2*G*self.At*self.At)-self.Htail
            target, _, n11, q11 = self.map_flow(hn, gate, frequency)
            return q-target, h, hn, n11, q11

        self.q_table = float(inputs['initial_Q_m3_s'])
        # The fixed map is not renormalized to force this reported flow.
        self.table_flow_audit = self.steady_record(self.q_table, steady)
        q_equilibrium = brentq(lambda q: steady(q)[0], 0., 1.5*self.q_table, xtol=1e-12)
        q = q_equilibrium if initial_flow == 'map-steady' else self.q_table
        self.initial = self.steady_record(q, steady)
        self.initial['mode'] = initial_flow
        self.initial['equilibrium_flow_m3_s'] = float(q_equilibrium)
        self.initial['gate_percent'] = gate
        self.initial['frequency_hz'] = frequency
        self.initial['speed_rpm'] = 60*frequency/self.poles
        self.H = steady(q)[1]
        self.Hinitial = self.H.copy()
        self.qt = float(q)
        self.qinitial = float(q)
        self.pipes = []
        for i, (number, d, length, speed, factor) in enumerate(data):
            geo = (f'P{int(number)}', i, i+1, float(length), float(d))
            pipe = prc.Pipe(geo, dx, float(speed), dt, self.H, float(q))
            pipe.fr = Darcy(d, factor)
            if not np.issubdtype(pipe.Q.dtype, np.floating):
                raise TypeError('All initial flow arrays must be floating point')
            self.pipes.append(pipe)
        self.port_nodes = np.array([[p.u, p.v] for p in self.pipes]).ravel()
        self.K = np.zeros((2*len(self.pipes), len(self.H)))
        for e, pipe in enumerate(self.pipes):
            self.K[2*e:2*e+2, [pipe.u, pipe.v]] = pipe.K
        self.port_fr = Darcy(np.repeat(data[:, 1], 2), np.repeat(data[:, 4], 2))
        self.last_ports = np.array([[q, -q] for _ in self.pipes], dtype=float).ravel()
        self.max_char = self.max_node = self.max_reservoir = self.max_turbine = 0.
        self.max_modvol = self.cum_modvol = self.max_physical = self.cum_physical = 0.
        self.max_iteration = 0
        self.max_head_drift = self.max_flow_drift = 0.
        self.min_reservoir_flow = float(q)
        self.min_net_head = self.initial['net_head_m']
        self.min_pressure_head = self.H[-1]-self.z

    def steady_record(self, q, fn):
        residual, heads, hn, n11, q11 = fn(q)
        return {'flow_m3_s': float(q), 'heads_m': heads.tolist(),
                'pressure_head_m': float(heads[-1]-self.z), 'net_head_m': float(hn),
                'n11': float(n11), 'Q11': float(q11),
                'map_flow_m3_s': float(q-residual), 'map_flow_residual_m3_s': float(residual)}

    def heads_at_flow(self, q):
        h = np.empty(len(self.geos)+1, dtype=float)
        # Eq.22: the 1 is the conversion from reservoir total head to piezometric head.
        h[0] = self.Hres-(1+self.entrance_K)*q*q/(2*G*self.A0*self.A0)
        for i, (_, d, length, _, factor) in enumerate(self.geos):
            area = np.pi*d*d/4
            h[i+1] = h[i]-factor*length*q*abs(q)/(2*G*d*area*area)
        return h

    def map_flow(self, hn, gate_percent, frequency_hz, track=False):
        if hn <= 0:
            raise ValueError('Nonpositive turbine net head')
        if gate_percent <= 1e-12:
            return 0., 0., math.nan, 0.
        n = 60*frequency_hz/self.poles
        n11 = n*self.Dr/math.sqrt(hn)
        q11, slope = self.mapping.value(n11, gate_percent*self.angle_per_percent, track)
        q = self.Dr**2*math.sqrt(hn)*q11
        dqh = self.Dr**2/(2*math.sqrt(hn))*(q11-n11*slope)
        return q, dqh, n11, q11

    def evaluate(self, x, c, gate, frequency):
        h, qt = x[:-1], x[-1]
        ports, inv = self.port_fr.inverse(self.K@h+c, .5*self.dt)
        balance = np.bincount(self.port_nodes, weights=ports, minlength=len(h))
        jnode = np.zeros((len(h), len(h)))
        np.add.at(jnode, self.port_nodes, inv[:, None]*self.K)
        r = np.empty(len(x))
        jac = np.zeros((len(x), len(x)))
        coef = (1+self.entrance_K)/(2*G*self.A0*self.A0)
        r[0] = h[0]-self.Hres+coef*ports[0]**2
        jac[0, :-1] = 2*coef*ports[0]*inv[0]*self.K[0]
        jac[0, 0] += 1
        r[1:-1] = balance[1:]
        r[-2] += qt
        jac[1:-1, :-1] = jnode[1:]
        jac[-2, -1] = 1
        hn = h[-1]+qt*qt/(2*G*self.At*self.At)-self.Htail
        target, derivative, _, _ = self.map_flow(hn, gate, frequency)
        r[-1] = qt-target
        jac[-1, -2] = -derivative
        jac[-1, -1] = 1-derivative*qt/(G*self.At*self.At)
        return r, jac, ports, hn

    def jacobian_check(self):
        for pipe in self.pipes:
            pipe.prepare(self.dt)
        c = np.concatenate([p.c for p in self.pipes])
        x = np.r_[self.H, self.qt]
        gate, frequency = self.boundary.values(0.)
        analytic = self.evaluate(x, c, gate, frequency)[1]
        numerical = np.empty_like(analytic)
        for i in range(len(x)):
            eps = 1e-5
            delta = np.zeros_like(x)
            delta[i] = eps
            numerical[:, i] = (self.evaluate(x+delta, c, gate, frequency)[0]-self.evaluate(x-delta, c, gate, frequency)[0])/(2*eps)
        return float(np.max(abs(analytic-numerical)))

    def step(self):
        tnew = (self.steps+1)*self.dt
        gate, frequency = self.boundary.values(tnew)
        for pipe in self.pipes:
            pipe.prepare(self.dt)
        c = np.concatenate([p.c for p in self.pipes])
        x = np.r_[self.H, self.qt]
        for iteration in range(30):
            residual, jac, ports, hn = self.evaluate(x, c, gate, frequency)
            norm = float(np.max(abs(residual)))
            if norm < 2e-9:
                break
            delta = np.linalg.solve(jac, -residual)
            damping = 1.
            while damping >= 1/1024:
                try:
                    trial = self.evaluate(x+damping*delta, c, gate, frequency)[0]
                    newnorm = float(np.max(abs(trial)))
                except ValueError:
                    newnorm = math.inf
                if newnorm < norm or newnorm < 2e-9:
                    break
                damping *= .5
            else:
                raise RuntimeError(f'Newton line search failed t={tnew:g}, residual={norm:g}')
            x += damping*delta
        else:
            raise RuntimeError(f'Newton limit at t={tnew:g}')
        self.map_flow(hn, gate, frequency, track=True)
        old_external = self.last_ports[0]+self.last_ports[-1]
        new_external = ports[0]+ports[-1]
        dv = correction = 0.
        for i, pipe in enumerate(self.pipes):
            volume, _, corr, characteristic = pipe.update(x[:-1], ports[2*i:2*i+2], self.dt)
            dv += volume
            correction += corr
            self.max_char = max(self.max_char, characteristic)
            if characteristic > 1e-7:
                raise RuntimeError(f'Actual characteristic residual {characteristic:g} in {pipe.name} at t={tnew:g}')
        physical = dv-.5*self.dt*(old_external+new_external)
        modified = physical+correction
        self.cum_physical += physical
        self.cum_modvol += modified
        self.max_physical = max(self.max_physical, abs(physical))
        self.max_modvol = max(self.max_modvol, abs(modified))
        self.max_node = max(self.max_node, float(max(abs(residual[1:-1]))))
        self.max_reservoir = max(self.max_reservoir, abs(float(residual[0])))
        self.max_turbine = max(self.max_turbine, abs(float(residual[-1])))
        self.max_iteration = max(self.max_iteration, iteration)
        self.H, self.qt = x[:-1], float(x[-1])
        self.last_ports = ports
        self.steps += 1
        self.t = tnew
        self.min_reservoir_flow = min(self.min_reservoir_flow, float(ports[0]))
        self.min_net_head = min(self.min_net_head, hn)
        self.min_pressure_head = min(self.min_pressure_head, self.H[-1]-self.z)
        for pipe in self.pipes:
            self.max_flow_drift = max(self.max_flow_drift, float(np.max(abs(pipe.Q-self.qinitial))))
            expected = np.linspace(self.Hinitial[pipe.u], self.Hinitial[pipe.v], pipe.N+1)
            self.max_head_drift = max(self.max_head_drift, float(np.max(abs(pipe.H-expected))))

    def row(self):
        gate, frequency = self.boundary.values(self.t)
        hn = self.H[-1]+self.qt**2/(2*G*self.At**2)-self.Htail
        _, _, n11, q11 = self.map_flow(hn, gate, frequency)
        return [self.t, self.H[-1]-self.z, self.H[-1], hn, self.qt, self.last_ports[0],
                gate, gate*self.angle_per_percent, frequency, 60*frequency/self.poles, n11, q11, self.H[0]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gate', type=Path, required=True)
    parser.add_argument('--frequency', type=Path, required=True)
    parser.add_argument('--map', type=Path, default=HERE/'map_digitization/figure5_map_for_solver.csv')
    parser.add_argument('--inputs', type=Path, default=HERE/'case_inputs.json')
    parser.add_argument('--pipes', type=Path, default=HERE/'pipe_inputs.csv')
    parser.add_argument('--dt', type=float, default=.01)
    parser.add_argument('--dx', type=float, default=10.)
    parser.add_argument('--duration', type=float, required=True)
    parser.add_argument('--initial-flow', choices=['map-steady', 'reported'], default='map-steady')
    parser.add_argument('--input-edge-hold-max', type=float, default=0.,
                        help='Explicit maximum constant endpoint extension in seconds; no time shift')
    parser.add_argument('--hold', action='store_true')
    parser.add_argument('--event', default='unspecified')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if min(args.dt, args.dx, args.duration) <= 0:
        raise ValueError('Positive dt, dx and duration required')
    inputs = json.loads(args.inputs.read_text())
    boundary = Boundary(args.gate, args.frequency, args.hold, args.input_edge_hold_max)
    mapping = RunnerMap(args.map)
    plant = Plant(args.dt, args.dx, inputs, args.pipes, boundary, mapping, args.initial_flow)
    jacobian_error = plant.jacobian_check()
    if jacobian_error > 1e-6:
        raise RuntimeError(f'Analytic Jacobian finite-difference check failed: {jacobian_error:g}')
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out/'source_used.py').write_bytes(CODE_BYTES)
    (args.out/'original_prc_used.py').write_bytes(SOURCE.read_bytes())
    rows = [plant.row()]
    nsteps = math.floor(args.duration/args.dt+1e-9)
    start = time.perf_counter()
    for _ in range(nsteps):
        plant.step()
        rows.append(plant.row())
    elapsed = time.perf_counter()-start
    rows = np.asarray(rows)
    np.savetxt(args.out/'history.csv', rows, delimiter=',', comments='',
               header='time_s,pressure_head_m,turbine_piezometric_head_m,turbine_net_head_m,turbine_flow_m3_s,reservoir_flow_m3_s,gate_percent,gate_angle_deg,frequency_hz,speed_rpm,n11,Q11,pipe_entrance_piezometric_head_m')
    # A second initial check uses the paper's rounded tabulated n,Hn exactly.
    n11_table = inputs['initial_rotational_speed_rpm']*plant.Dr/math.sqrt(inputs['initial_net_head_m'])
    q11_table, _ = mapping.value(n11_table, inputs['initial_gate_angle_degrees'])
    qmap_table = plant.Dr**2*math.sqrt(inputs['initial_net_head_m'])*q11_table
    out = {'status': 'hydraulic prototype reproduction; no observed pressure read or fitted',
           'event': args.event, 'hold': args.hold, 'dt_s': args.dt, 'dx_max_m': args.dx,
           'requested_duration_s': args.duration, 'actual_duration_s': plant.t,
           'steps': nsteps, 'pipe_count': len(plant.pipes), 'node_count': len(plant.H),
           'reaches': sum(p.N for p in plant.pipes),
           'cfl_range': [min(p.alpha for p in plant.pipes), max(p.alpha for p in plant.pipes)],
           'initial': plant.initial, 'reported_flow_state_audit': plant.table_flow_audit,
           'reported_table_map_audit': {'n11': n11_table, 'Q11': q11_table, 'map_flow_m3_s': qmap_table,
                'reported_flow_m3_s': plant.q_table, 'relative_flow_difference_percent': 100*(qmap_table/plant.q_table-1)},
           'jacobian_fd_max_abs_error': jacobian_error,
           'max_characteristic_residual_m3_s': plant.max_char,
           'max_nodal_continuity_residual_m3_s': plant.max_node,
           'max_reservoir_equation_residual_m': plant.max_reservoir,
           'max_turbine_map_residual_m3_s': plant.max_turbine,
           'max_modified_volume_residual_m3': plant.max_modvol,
           'cumulative_modified_volume_residual_m3': plant.cum_modvol,
           'max_physical_volume_defect_m3': plant.max_physical,
           'cumulative_physical_volume_defect_m3': plant.cum_physical,
           'max_newton_iterations': plant.max_iteration,
           'max_initial_head_change_m': plant.max_head_drift,
           'max_initial_flow_change_m3_s': plant.max_flow_drift,
           'min_turbine_net_head_m': plant.min_net_head,
           'min_turbine_pressure_head_m': plant.min_pressure_head,
           'min_reservoir_flow_m3_s': plant.min_reservoir_flow,
           'peak_turbine_pressure_head_m': float(max(rows[:, 1])),
           'peak_time_s': float(rows[np.argmax(rows[:, 1]), 0]),
           'map_n11_evaluated_range': [mapping.min_seen, mapping.max_seen] if mapping.calls else None,
           'closed_gate_time_s': boundary.closed_time,
           'frequency_record_end_s': float(boundary.frequency[-1, 0]),
           'input_edge_hold_allowed_s': args.input_edge_hold_max,
           'input_edge_hold_actual_uses': boundary.edge_uses,
           'diagnostic_seconds_not_comparative_benchmark': elapsed,
           'files': {name: {'path': str(path.resolve()), 'sha256': sha(path)} for name, path in
                     [('gate', args.gate), ('frequency', args.frequency), ('map', args.map),
                      ('case', args.inputs), ('pipes', args.pipes), ('reused_prc', SOURCE)]},
           'code_sha256': hashlib.sha256(CODE_BYTES).hexdigest(),
           'assumptions_and_scope': [
               'Original PRC crossed-trapezoidal equations and pipe interior Schur elimination',
               'Seven pipes, six ideal internal series junctions and eight hydraulic nodes; no added kinetic correction at diameter change, as source Eqs9-10',
               'Constant Darcy f=.025 and reservoir Eq22 with (1+K) velocity head; no pressure fit',
               'Fig5 native-vector map, linear interpolation in n11 then gate angle; no normalization or extrapolation',
               'Proportional gate-percent-to-angle conversion 22.5 degrees/82 percent',
               'Measured frequency prescribes n=60f/18; rotor/governor prediction is not validated',
               'At zero gate Q=0 and frequency/speed are NaN rather than extrapolated measurements',
               'Initial map-steady flow follows fixed source map and prescribed boundary inputs unless reported audit requested',
               'Physical and modified storage residuals recorded separately for crossed source integration',
               'No measured pressure series is passed to the model or used for tuning']}
    (args.out/'summary.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(json.dumps({key: out[key] for key in ['event', 'hold', 'dt_s', 'dx_max_m', 'initial',
          'peak_turbine_pressure_head_m', 'peak_time_s', 'max_characteristic_residual_m3_s',
          'max_nodal_continuity_residual_m3_s', 'max_turbine_map_residual_m3_s',
          'cumulative_modified_volume_residual_m3', 'diagnostic_seconds_not_comparative_benchmark']}, indent=2))


if __name__ == '__main__':
    main()
