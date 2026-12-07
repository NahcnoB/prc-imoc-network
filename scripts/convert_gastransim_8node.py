#!/usr/bin/env python3
"""Convert the published GasTranSim 8-node input, with audited shared steady IC.

Requires numpy. Does not execute either transient solver or fit its output.
Original files are copied unchanged; geometry and boundary knots are retained.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil

import numpy as np


def steady_newton(residual, guess, pressure_count):
    """Small independent continuous steady solve with a central-difference Jacobian."""
    x = np.asarray(guess, dtype=float)
    for _ in range(60):
        r = residual(x)
        norm = float(np.max(np.abs(r)))
        if norm < 2e-13:
            return x
        jac = np.empty((len(x), len(x)))
        for j in range(len(x)):
            h = 1e-5 * max(1, abs(x[j]))
            dx = np.zeros(len(x));dx[j] = h
            jac[:, j] = (residual(x+dx)-residual(x-dx))/(2*h)
        change = np.linalg.solve(jac, -r)
        for trial in range(40):
            candidate = x + (0.5**trial)*change
            if min(candidate[:pressure_count]) > 0 and np.max(np.abs(residual(candidate))) < norm:
                x = candidate
                break
        else:
            raise RuntimeError("continuous steady Newton line search failed")
    raise RuntimeError("continuous steady Newton iteration limit reached")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--dt", type=float, default=20.0)
    ap.add_argument("--dx", type=float, default=1000.0)
    ap.add_argument("--duration", type=float, default=86400.0)
    args = ap.parse_args()
    if not all(math.isfinite(v) and v > 0 for v in (args.dt, args.dx, args.duration)):
        raise ValueError("dt, dx and duration must be positive and finite")
    if args.output.exists():
        raise ValueError("output must be new; conversion never overwrites a case")
    files = {name: json.loads((args.source / (name + ".json")).read_text())
             for name in ("network", "bc", "ic", "params")}
    net, bc, ic = (files[k] for k in ("network", "bc", "ic"))
    params = files["params"]["simulation_params"]
    if params["units (SI = 0, standard = 1)"] != 0 or params["Initial time"] != 0:
        raise ValueError("only the SI, zero-start public case is supported")
    if args.duration > params["Final time"]:
        raise ValueError("requested duration exceeds supplied reference horizon")
    R = 8.314  # GasTranSim src/io/data_utils.jl reference constant, explicitly preserved.
    temperature = params["Temperature (K):"]
    molar_mass = 0.02896 * params["Gas specific gravity (G):"]
    b2 = R * temperature / molar_mass
    nodes, pipes, comps = [sorted(net[k], key=int) for k in ("nodes", "pipes", "compressors")]
    if (len(nodes), len(pipes), len(comps)) != (8, 5, 3):
        raise ValueError("this converter is specifically for the source 8-node, 5-pipe, 3-compressor case")
    ni = {key: i for i, key in enumerate(nodes)}
    n, m = len(nodes), len(pipes)
    for group in bc.values():
        for s in group.values():
            if len(s["time"]) != len(s["value"]) or not all(np.isfinite(s["time"]) & np.isfinite(s["value"])):
                raise ValueError("invalid boundary arrays")
            if s["time"][0] != 0 or s["time"][-1] < args.duration or np.any(np.diff(s["time"]) <= 0):
                raise ValueError("boundary coverage/order is invalid")
    for c in bc["boundary_compressor"].values():
        if len(c["control_type"]) != len(c["time"]) or any(v != 0 for v in c["control_type"]):
            raise ValueError("only prescribed pressure-ratio compressor controls are supported")
        if min(c["value"]) < 1:
            raise ValueError("pressure ratios must be at least one")
    demands = {key: bc["boundary_nonslack_flow"].get(key, {"value": [0]})["value"][0] for key in nodes}
    slack = {key: s["value"][0] for key, s in bc["boundary_pslack"].items()}
    ratios = {key: bc["boundary_compressor"][key]["value"][0] for key in comps}
    # Dimensionless residuals: continuity/300 kg/s; pipe p² equation/1e12 Pa²;
    # pressure/1e6 Pa. This solves the continuous, constant-R isothermal steady
    # equations, independently of either transient discretization.
    def residual(x):
        p = x[:n] * 1e6
        flow = x[n:n+m] * 300
        cq = x[n+m:] * 300
        balances = np.array([demands[key] for key in nodes], dtype=float)
        pipe_rows, comp_rows = [], []
        for k, key in enumerate(pipes):
            v = net["pipes"][key]
            a, z = ni[str(v["from_node"])], ni[str(v["to_node"])]
            area = math.pi * v["diameter"] ** 2 / 4
            drop = v["friction_factor"] * b2 * v["length"] * flow[k] * abs(flow[k]) / (v["diameter"] * area**2)
            pipe_rows.append((p[a]**2 - p[z]**2 - drop) / 1e12)
            balances[a] += flow[k]
            balances[z] -= flow[k]
        for k, key in enumerate(comps):
            v = net["compressors"][key]
            a, z = ni[str(v["from_node"])], ni[str(v["to_node"])]
            balances[a] += cq[k]
            balances[z] -= cq[k]
            comp_rows.append((p[z] - ratios[key] * p[a]) / 1e6)
        node_rows = [(p[ni[key]] - slack[key]) / 1e6 if key in slack else balances[ni[key]] / 300 for key in nodes]
        return np.array(node_rows + pipe_rows + comp_rows)
    guess = [ic["initial_nodal_pressure"][k] / 1e6 for k in nodes]
    guess += [ic["initial_pipe_flow"][k] / 300 for k in pipes]
    guess += [ic["initial_compressor_flow"][k] / 300 for k in comps]
    answer = steady_newton(residual, guess, n)
    residual_norm = float(np.max(np.abs(residual(answer))))
    pressure = {key: float(answer[ni[key]] * 1e6) for key in nodes}
    pressure.update(slack)  # exact supplied value, removing only solver roundoff
    for key in comps:  # source compressor connections have no compressor chains
        v = net["compressors"][key]
        pressure[str(v["to_node"])] = ratios[key] * pressure[str(v["from_node"])]
    flow = {key: float(answer[n+k] * 300) for k, key in enumerate(pipes)}
    comp_flow = {key: float(answer[n+m+k] * 300) for k, key in enumerate(comps)}
    if min(comp_flow.values()) < 0:
        raise ValueError("reference steady state requires reverse compressor flow")
    shared = {
        "initial_nodal_pressure": pressure,
        "initial_nodal_flow": {key: float(demands[key]) for key in nodes},
        "initial_pipe_flow": flow,
        "initial_compressor_flow": comp_flow,
        "initial_compressor_ratio": ratios,
        "initial_compressor_pressure_in": {key: pressure[str(net["compressors"][key]["from_node"])] for key in comps},
        "initial_compressor_pressure_out": {key: pressure[str(net["compressors"][key]["to_node"])] for key in comps},
        "initial_pipe_pressure_in": {key: pressure[str(net["pipes"][key]["from_node"])] for key in pipes},
        "initial_pipe_pressure_out": {key: pressure[str(net["pipes"][key]["to_node"])] for key in pipes},
    }
    adjustments = []
    for group, values in shared.items():
        for key, value in values.items():
            old = ic.get(group, {}).get(key)
            adjustments.append({"group": group, "id": key, "source_value": old,
                                "shared_value": value, "difference": None if old is None else value-old})
    args.output.mkdir(parents=True)
    def write_csv(name, header, rows):
        with (args.output/name).open("w", newline="") as f:
            writer = csv.writer(f);writer.writerow(header);writer.writerows(rows)
    (args.output/"fluid.cfg").write_text(
        f"model=ideal_isothermal\nfluid=natural_gas\ntemperature_k={temperature:.17g}\n"
        f"molar_mass_kg_mol={molar_mass:.17g}\nuniversal_gas_constant_j_mol_k={R}\n"
        f"dt_s={args.dt:.17g}\nduration_s={args.duration:.17g}\nmax_mach=0.3\n")
    write_csv("nodes.csv", ["node_id","kind","initial_pressure_pa"],
              [[key,"pressure" if key in slack else "demand",pressure[key]] for key in nodes])
    pipe_rows, profiles = [], []
    for key in pipes:
        v = net["pipes"][key];a,z = str(v["from_node"]),str(v["to_node"])
        reaches = max(1, math.ceil(v["length"]/args.dx))
        pipe_rows.append([key,a,z,v["length"],v["diameter"],v["friction_factor"],flow[key],reaches])
        for j in range(reaches+1):
            value = math.sqrt((1-j/reaches)*pressure[a]**2+(j/reaches)*pressure[z]**2)
            if j == 0: value = pressure[a]
            if j == reaches: value = pressure[z]
            profiles.append([key,j,value])
    write_csv("pipes.csv",["pipe_id","start_node","end_node","length_m","diameter_m","friction_factor","initial_mass_flow_kg_s","reaches"],pipe_rows)
    write_csv("initial_profiles.csv",["pipe_id","grid_index","pressure_pa"],profiles)
    rows = []
    for key in nodes:
        s = bc["boundary_pslack"].get(key) if key in slack else bc["boundary_nonslack_flow"].get(key)
        s = s or {"time":[0,args.duration],"value":[0,0]}
        rows += [[t,key,v] for t,v in zip(s["time"],s["value"])]
    write_csv("boundaries.csv",["time_s","node_id","value"],rows)
    write_csv("compressors.csv",["compressor_id","start_node","end_node","initial_mass_flow_kg_s","allow_reverse_flow"],
              [[key,net["compressors"][key]["from_node"],net["compressors"][key]["to_node"],comp_flow[key],"false"] for key in comps])
    write_csv("compressor_ratios.csv",["time_s","compressor_id","pressure_ratio"],
              [[t,key,v] for key in comps for t,v in zip(bc["boundary_compressor"][key]["time"],bc["boundary_compressor"][key]["value"])])
    (args.output/"shared_initial_conditions.json").write_text(json.dumps(shared, indent=2)+"\n")
    original_dir = args.output/"source_original";original_dir.mkdir()
    sources = []
    for key in files:
        source = args.source/(key+".json");shutil.copyfile(source,original_dir/source.name)
        sources.append({"path":str(source.resolve()),"sha256":hashlib.sha256(source.read_bytes()).hexdigest()})
    manifest = {
        "status":"converted_not_validated", "source_commit":"24101886a208932ec22a0630b64684e4a2aa51a9",
        "source_url":"https://github.com/kaarthiksundar/GasTranSim.jl/tree/24101886a208932ec22a0630b64684e4a2aa51a9/examples/data/8-node",
        "label":"source-geometry/boundary-matched numerical comparison with shared continuous steady initial conditions",
        "field_measurements":False,"source_files":sources,
        "initialization":"continuous ideal-isothermal p-squared profile; rounded source IC preserved separately, not fitted to transient output",
        "steady_scaled_residual_max":residual_norm,"initial_condition_adjustments":adjustments,
        "gas_constant_j_mol_k":R,"temperature_k":temperature,"molar_mass_kg_mol":molar_mass,"b_squared_m2_s2":b2,
        "maximum_dx_m":args.dx,"dt_s":args.dt,"duration_s":args.duration,
        "compressor_policy":"forward prescribed pressure ratio; no fuel, power, thermal, speed, capacity limit or bypass model",
        "unused_source_constraints":"network.json compressor c_max/max_flow/max_power are optimization bounds, not implemented operating controls; supplied BC already exceeds some bounds",
        "spatial_profile_note":"continuous p-squared steady profile is not an exact PRC discrete equilibrium; check startup drift under mesh refinement",
        "converter_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (args.output/"conversion_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps({"output":str(args.output.resolve()),"steady_residual":residual_norm,"pressure_pa":pressure,"pipe_mass_flow_kg_s":flow,"compressor_mass_flow_kg_s":comp_flow},indent=2))


if __name__ == "__main__":
    main()
