#!/usr/bin/env python3
"""Gibbs-energy curves for the diagram page's "x-ray" view (PI, 15 Dec 2026).

For each calculated binary diagram, at every temperature of a 25 K grid inside the plotted range, writes the molar
Gibbs energy of each phase of the diagram's phase selection as a function of x, from pycalphad `calculate` with the
same TDB text the diagram used (compute_binary_diagrams.prepare_source). A phase's curve is the lowest sampled energy in
each composition bin (its minimum over internal degrees of freedom, as sampled); a phase with a single composition is a
point. Energies are referenced to the stable pure elements at that temperature (the lowest end-point value among the
phases), so the reference line is G = 0 at both ends. Curve values are stored in 10 J/mol-atom steps, delta-encoded.
  add_gibbs_curves.py DIAGRAM_JSON_DIR TDB_DIR OUT_DIR [names...] [--workers N] [--step 25] [--cap 40000]
Output OUT_DIR/<diagram>.json: {tdb, sha256, engine, x_component, T:[...], x_step, phases:[...],
  curves: {T_index: {phase: [i0, [g_i0, g_i0+1, ...]] or {"x":[...],"g":[...]} }}, ref: {T_index: [gA, gB]}}
Curves are kept only where they lie within `cap` J/mol-atom above the reference line (null outside)."""
import argparse, json, os, sys, time, math, multiprocessing as mp, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def plotted_range(d):
    Ts = [t for seg in d["regions"] for p in seg for t in p["T"]] + [i["T"] for i in d["invariants"]]
    return max(d["T_range"][0], min(Ts) - 50), min(d["T_range"][1], max(Ts) + 80)

def _alarm(s, f): raise TimeoutError("gibbs curves exceeded time limit")
def one(args):
    try: return _one(args)
    except Exception as e: return os.path.basename(args[0]), "failed", f"{type(e).__name__}: {str(e)[:160]}"

def _one(args):
    jf, tdbdir, outdir, step, cap, nb = args
    Q = 10                                            # J/mol-atom resolution of stored curves
    import signal; signal.signal(signal.SIGALRM, _alarm); signal.alarm(1800)
    import numpy as np
    from pycalphad import Database, calculate, variables as v
    from compute_binary_diagrams import prepare_source
    name = os.path.basename(jf); of = os.path.join(outdir, name)
    d = json.load(open(jf))
    if d.get("status") != "ok": return name, "skip", d.get("status")
    if os.path.exists(of): return name, "exists", 0
    t0 = time.time()
    raw = open(os.path.join(tdbdir, d["tdb"]), "rb").read()
    import hashlib
    if hashlib.sha256(raw).hexdigest() != d["sha256"]: return name, "failed", "TDB sha256 differs from the diagram's"
    text, _, _ = prepare_source(raw); db = Database(text)
    comps = d["components"] + (["VA"] if "VA" in db.elements else []); b = d["x_component"]
    lo, hi = plotted_range(d)
    Ts = np.arange(math.ceil(lo / step) * step, hi + 1e-9, step, dtype=float)
    edges = np.linspace(0, 1, nb + 1); centers = np.linspace(0, 1, nb)
    raw_curves = {}                                   # phase -> (T, nb) min GM per bin, or point list
    for ph in d["phases"]:
        try:
            c = calculate(db, comps, ph, T=Ts, P=101325, N=1, pdens=500, output="GM")
        except Exception as e:
            raw_curves[ph] = ("error", f"{type(e).__name__}: {str(e)[:100]}"); continue
        X = c.X.sel(component=b).values.squeeze(); G = c.GM.values.squeeze()   # dims (T, points)
        X = X.reshape(len(Ts), -1) if X.ndim > 1 else np.broadcast_to(X, (len(Ts), X.shape[-1]))
        G = G.reshape(len(Ts), -1)
        ok = np.isfinite(G) & np.isfinite(X)
        span = np.nanmax(np.where(ok, X, np.nan)) - np.nanmin(np.where(ok, X, np.nan))
        if span < 1e-6:                               # stoichiometric phase: one composition
            x0 = float(np.nanmedian(X[ok]))
            raw_curves[ph] = ("point", x0, np.nanmin(np.where(ok, G, np.inf), axis=1)); continue
        # exact end points (bin by rounding to the grid; centers include 0 and 1)
        idx = np.clip(np.rint(X * (nb - 1)).astype(int), 0, nb - 1)
        M = np.full((len(Ts), nb), np.inf)
        for i in range(len(Ts)):
            m = ok[i]; np.minimum.at(M[i], idx[i, m], G[i, m])
        raw_curves[ph] = ("curve", M)
    # reference: stable pure elements = lowest end value among phases (curves at bins 0, nb-1; points at x=0 or 1)
    gA = np.full(len(Ts), np.inf); gB = np.full(len(Ts), np.inf)
    for kind, *rest in raw_curves.values():
        if kind == "curve":
            M = rest[0]
            if np.isfinite(M[:, 0]).all(): gA = np.minimum(gA, M[:, 0])
            if np.isfinite(M[:, -1]).all(): gB = np.minimum(gB, M[:, -1])
        elif kind == "point":
            if rest[0] < 1e-9: gA = np.minimum(gA, rest[1])
            if rest[0] > 1 - 1e-9: gB = np.minimum(gB, rest[1])
    if not (np.isfinite(gA).all() and np.isfinite(gB).all()): return name, "failed", "no pure-element reference"
    curves = {}; errors = {}
    for ph, (kind, *rest) in raw_curves.items():
        if kind == "error": errors[ph] = rest[0]; continue
        for i in range(len(Ts)):
            if kind == "curve":
                g = rest[0][i] - ((1 - centers) * gA[i] + centers * gB[i])
                keep = np.isfinite(g) & (g <= cap)
                if not keep.any(): continue
                j = np.nonzero(keep)[0]; i0, i1 = int(j[0]), int(j[-1])
                vals, prev = [], None                 # 10 J steps, delta-encoded along x; null restarts the run
                for x, k in zip(g[i0:i1 + 1], keep[i0:i1 + 1]):
                    if not k: vals.append(None); prev = None; continue
                    y = int(round(float(x) / Q)); vals.append(y if prev is None else y - prev); prev = y
                curves.setdefault(str(i), {})[ph] = [i0, vals]
            else:
                x0 = rest[0]; g = float(rest[1][i]) - ((1 - x0) * gA[i] + x0 * gB[i])
                if math.isfinite(g) and g <= cap: curves.setdefault(str(i), {})[ph] = {"x": round(x0, 5), "g": int(round(g))}
    import pycalphad
    rec = {"tdb": d["tdb"], "sha256": d["sha256"], "engine": "pycalphad " + pycalphad.__version__,
           "x_component": b, "T": [float(t) for t in Ts], "x_step": 1 / (nb - 1), "x_points": nb,
           "phases": d["phases"], "cap_J": cap, "g_step_J": Q, "encoding": "curves: [i0, values] with values in g_step_J units, first value of each run absolute, then differences; null = above cap; points: {x, g} in J", "curves": curves,
           "ref": {str(i): [round(float(gA[i]), 1), round(float(gB[i]), 1)] for i in range(len(Ts))},
           "phase_errors": errors,
           "note": "G per mole of atoms relative to the stable pure elements at T; a phase's curve is its lowest sampled energy per composition bin (pycalphad calculate, pdens 500); kept where within cap_J of the reference line"}
    json.dump(rec, open(of, "w"), separators=(",", ":"))
    return name, "ok", round(time.time() - t0, 1)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("dir"); ap.add_argument("tdbdir"); ap.add_argument("out")
    ap.add_argument("names", nargs="*"); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--step", type=float, default=25.0); ap.add_argument("--cap", type=float, default=40000.0)
    ap.add_argument("--bins", type=int, default=101); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    files = [os.path.join(a.dir, n) for n in (a.names or sorted(os.listdir(a.dir))) if n.endswith(".json") and n != "index.json"]
    with mp.Pool(a.workers, maxtasksperchild=4) as pool:
        for r in pool.imap_unordered(one, [(f, a.tdbdir, a.out, a.step, a.cap, a.bins) for f in files]): print(*r, flush=True)

if __name__ == "__main__":
    main()
