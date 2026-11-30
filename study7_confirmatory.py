#!/usr/bin/env python3
"""Study 7 (preregistered): slowing after failed and successful stops in the stop-signal task of the UCLA Consortium for
Neuropsychiatric Phenomics (OpenNeuro ds000030), participants with a diagnosis other than CONTROL.
Usage:
  python3 study7_confirmatory.py <ds000030 folder with participants.tsv and events files> OUT.json            registered analysis
  python3 study7_confirmatory.py <folder> OUT.json --counts      counts that use no response time (the ReactionTime column is not read)
  python3 study7_confirmatory.py <folder> OUT.json --synthetic   every response time replaced by a random number
  optional 4th/5th argument --group=CONTROL : the same analysis for the control participants (used only to validate the code on
  the data of Study 5, which had been analyzed before)
Trials: rows with trial_type GO or STOP, in order, per file; the scanner session and the session before the scan are two runs.
Kinds: g = correct go trial; x = other go trial; f = failed stop (UnsuccessfulStop); s = successful stop (SuccessfulStop)."""
import glob, json, os, sys
import numpy as np, pandas as pd
RT_MIN, RT_MAX = 0.15, 3.0
NB, SEED = 10000, 20261290
MIN_EVENTS, MIN_GO_PAIRS, MIN_F_PAIRS = 2, 10, 4

def r4(x): return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else round(float(x), 4)

def load(folder, group=None, counts=False, rng=None):
    """participant -> dict(diagnosis, runs); run = dict(session, trials); trial = [kind, rt_s, stimulus, ssd_s]"""
    pt = pd.read_csv(glob.glob(os.path.join(folder, "**", "participants.tsv"), recursive=True)[0], sep="\t", dtype=str)
    diag = dict(zip(pt.participant_id, pt.diagnosis)); S = {}
    for f in sorted(glob.glob(os.path.join(folder, "**", "*_task-stopsignal*_events.tsv"), recursive=True)):
        sub = os.path.basename(f).split("_")[0]; dg = diag.get(sub)
        if dg is None or (group is None and dg == "CONTROL") or (group is not None and dg != group): continue
        use = (lambda c: c != "ReactionTime") if counts else None
        d = pd.read_csv(f, sep="\t", usecols=use); d = d[d.trial_type.isin(["GO", "STOP"])]; run = []
        for r in d.itertuples(index=False):
            out = str(r.TrialOutcome); rt = np.nan if counts else float(r.ReactionTime)
            if r.trial_type == "GO": k = "g" if (out == "SuccessfulGo" and str(r.SubjectResponseCorrectness) == "CorrectResponse") else "x"
            else: k = "s" if out == "SuccessfulStop" else ("f" if out == "UnsuccessfulStop" else None)
            if k is None: continue
            run.append([k, rt, str(r.PresentedStimulusArrowDirection), float(r.StopSignalDelay)])
        S.setdefault(sub, dict(diagnosis=dg, runs=[]))["runs"].append(dict(session="training" if "stopsignaltraining" in os.path.basename(f) else "scanner", trials=run))
    if not counts:
        vals = np.array([t[1] for p in S.values() for run in p["runs"] for t in run["trials"] if t[0] in "gf" and np.isfinite(t[1]) and t[1] > 0])
        scale = 0.001 if np.median(vals) > 10 else 1.0
        for p in S.values():
            for run in p["runs"]:
                for t in run["trials"]:
                    t[1] = t[1] * scale if np.isfinite(t[1]) else np.nan
                    if rng is not None and t[0] in "gfx": t[1] = float(rng.lognormal(np.log(0.5), 0.25))
    return S

def go(t, counts=False): return t[0] == "g" and (counts or (np.isfinite(t[1]) and RT_MIN <= t[1] <= RT_MAX))
def fv(t): return t[0] == "f" and np.isfinite(t[1]) and RT_MIN <= t[1] <= RT_MAX

def detrend(trials):
    """subtracts the least-squares line of correct go RT on trial position within the run from every RT"""
    x = np.array([i for i, t in enumerate(trials) if go(t)])
    if len(x) < 10: return trials
    y = np.array([trials[i][1] for i in x]); b = np.polyfit(x, y, 1)[0]
    return [[t[0], t[1] - b * (i - x.mean()) if np.isfinite(t[1]) else t[1], t[2], t[3]] for i, t in enumerate(trials)]

def events(runs, k=1, counts=False, keep=lambda t: True):
    """per kind of trial n: (RT(n - k), RT(n + k), stimulus of n + 1 same as of n) in ms; scored go trials at n - k .. n + k except n"""
    acc = {"f": [], "s": [], "g": []}
    for run in runs:
        T = run["trials"]
        for n in range(k, len(T) - k):
            t = T[n]
            if not (t[0] in "fs" or go(t, counts)) or not keep(t): continue
            if not all(go(T[n + j], counts) and go(T[n - j], counts) for j in range(1, k + 1)): continue
            acc[t[0]].append((T[n - k][1] * 1000, T[n + k][1] * 1000, t[2] == T[n + 1][2]))
    return acc

def dd(ev):
    if not all(len(ev[k]) >= MIN_EVENTS for k in "fsg"): return None
    ch = {k: np.mean([b - a for a, b, _ in ev[k]]) for k in "fsg"}
    return dict(dd_failed=ch["f"] - ch["g"], dd_successful=ch["s"] - ch["g"], failed_minus_successful=ch["f"] - ch["s"],
                pre_failed_minus_successful=np.mean([a for a, _, _ in ev["f"]]) - np.mean([a for a, _, _ in ev["s"]]),
                post_failed_minus_successful_no_baseline=np.mean([b for _, b, _ in ev["f"]]) - np.mean([b for _, b, _ in ev["s"]]))

def pairs(runs):
    """(run index, RT(n), delay in force, RT(n + 1)) in ms; n a scored go trial (g) or a failed stop with valid RT (f); n + 1 a scored
    go trial; delay in force: the delay of a stop trial, and for a go trial the delay of the next stop trial in the run"""
    out = {"g": [], "f": []}
    for ri, run in enumerate(runs):
        T = run["trials"]; nxt = np.nan; dl = [np.nan] * len(T)
        for i in range(len(T) - 1, -1, -1):
            if T[i][0] in "fs" and np.isfinite(T[i][3]): nxt = T[i][3]
            dl[i] = nxt
        for n in range(len(T) - 1):
            a, b = T[n], T[n + 1]
            if not go(b) or not np.isfinite(dl[n]): continue
            if go(a): out["g"].append((ri, a[1] * 1000, dl[n] * 1000, b[1] * 1000))
            elif fv(a): out["f"].append((ri, a[1] * 1000, dl[n] * 1000, b[1] * 1000))
    return out

def residual(p):
    """delay-controlled residual: per participant, regression of RT(n + 1) on RT(n) and the delay in force among go pairs with run
    means removed; mean over failed pairs of observed minus predicted RT(n + 1)"""
    if len(p["g"]) < MIN_GO_PAIRS or len(p["f"]) < MIN_F_PAIRS: return None
    G = np.array(p["g"]); F = np.array(p["f"]); mu = {}; X = []; Y = []
    for ri in np.unique(G[:, 0]):
        T = G[G[:, 0] == ri]
        if len(T) < 5: continue
        mu[ri] = T[:, 1:].mean(0); X.append(T[:, 1:3] - mu[ri][:2]); Y.append(T[:, 3] - mu[ri][2])
    if not X: return None
    X = np.vstack(X); Y = np.concatenate(Y)
    if np.var(X[:, 0]) == 0: return None
    b = np.linalg.lstsq(X, Y, rcond=None)[0] if np.var(X[:, 1]) > 0 else np.array([(X[:, 0] * Y).sum() / (X[:, 0] ** 2).sum(), 0.0])
    res = [y - (mu[ri][2] + b[0] * (x - mu[ri][0]) + b[1] * (d - mu[ri][1])) for ri, x, d, y in F if ri in mu]
    return float(np.mean(res)) if len(res) >= MIN_F_PAIRS else None

def person(p):
    v = {}; runs = p["runs"]; det = [dict(session=r["session"], trials=detrend(r["trials"])) for r in runs]
    d = dd(events(runs))
    if d:
        v.update(d); ev = events(runs)
        v["median_failed_minus_successful"] = np.median([b - a for a, b, _ in ev["f"]]) - np.median([b - a for a, b, _ in ev["s"]])
        for nm, flag in (("repeat", True), ("change", False)):
            sub = {k: [b - a for a, b, r in ev[k] if r == flag] for k in "fs"}
            if all(len(sub[k]) >= MIN_EVENTS for k in "fs"): v[f"{nm}_failed_minus_successful"] = np.mean(sub["f"]) - np.mean(sub["s"])
        for ses in ("training", "scanner"):
            ds = dd(events([r for r in runs if r["session"] == ses]))
            if ds: v[f"{ses}_failed_minus_successful"] = ds["failed_minus_successful"]
        e2 = dd(events(runs, keep=lambda t: not (t[0] == "f" and np.isfinite(t[1]) and t[1] < t[3])))
        if e2: v["without_presignal_failed_minus_successful"] = e2["failed_minus_successful"]
    dt = dd(events(det))
    if dt: v.update({"detrended_" + k: x for k, x in dt.items()})
    r = residual(pairs(runs))
    if r is not None: v["residual_after_failed"] = r
    r = residual(pairs(det))
    if r is not None: v["detrended_residual_after_failed"] = r
    sl = {}                      # sums for pooled lag-1 slopes on detrended RTs, centered within participant, run, and kind
    pr = pairs(det)
    for k, nm in (("g", "lag1_go"), ("f", "lag1_failed")):
        sxy = sxx = 0.0; A = np.array(pr[k]) if pr[k] else np.zeros((0, 4))
        for ri in np.unique(A[:, 0]):
            T = A[A[:, 0] == ri]
            if len(T) < 2: continue
            x = T[:, 1] - T[:, 1].mean(); y = T[:, 3] - T[:, 3].mean(); sxy += float((x * y).sum()); sxx += float((x * x).sum())
        sl[nm] = (sxy, sxx)
    return v, sl

def summarize(V, SL, rng):
    subs = sorted(V); n = len(subs); out = {}
    for k in sorted(set(k for s in subs for k in V[s])):
        x = np.array([V[s][k] for s in subs if k in V[s]]); m = len(x)
        if m < 5: out[k] = dict(n=m); continue
        B = x[rng.integers(0, m, (NB, m))].mean(1)
        out[k] = dict(n=m, mean=r4(x.mean()), CI=[r4(np.quantile(B, .025)), r4(np.quantile(B, .975))], dz=r4(x.mean() / x.std(ddof=1)), share_positive=r4((x > 0).mean()))
    bi = rng.integers(0, n, (NB, n)); A = {nm: np.array([SL[s][nm] for s in subs]) for nm in ("lag1_go", "lag1_failed")}
    def sl(nm, ix): a = A[nm][ix]; return a[..., 0].sum(-1) / a[..., 1].sum(-1)
    est = {nm: sl(nm, np.arange(n)) for nm in A}; bs = {nm: sl(nm, bi) for nm in A}
    def cell(e, b): return dict(estimate=r4(e), CI=[r4(np.quantile(b, .025)), r4(np.quantile(b, .975))])
    out["slopes"] = {nm: cell(est[nm], bs[nm]) for nm in A}; out["slopes"]["lag1_failed_minus_go"] = cell(est["lag1_failed"] - est["lag1_go"], bs["lag1_failed"] - bs["lag1_go"])
    return out

def counts(S):
    C = []
    for s, p in S.items():
        T = [t for r in p["runs"] for t in r["trials"]]; ev = events(p["runs"], counts=True); nst = sum(t[0] in "fs" for t in T)
        pg = pf = 0
        for r in p["runs"]:
            tr = r["trials"]
            for n in range(len(tr) - 1):
                if tr[n + 1][0] == "g": pg += tr[n][0] == "g"; pf += tr[n][0] == "f"
        C.append(dict(diagnosis=p["diagnosis"], runs=len(p["runs"]), trials=len(T), go_correct=sum(t[0] == "g" for t in T), failed=sum(t[0] == "f" for t in T), successful=sum(t[0] == "s" for t in T),
                      p_respond=(sum(t[0] == "f" for t in T) / nst if nst else None), f_k1=len(ev["f"]), s_k1=len(ev["s"]), g_k1=len(ev["g"]), go_pairs=pg, failed_pairs=pf))
    d = pd.DataFrame(C); el = (d.f_k1 >= MIN_EVENTS) & (d.s_k1 >= MIN_EVENTS) & (d.g_k1 >= MIN_EVENTS)
    return dict(participants=len(C), by_diagnosis=d.diagnosis.value_counts().to_dict(), runs=d.runs.value_counts().to_dict(), median=d.median(numeric_only=True).round(2).to_dict(),
                eligible_double_difference=int(el.sum()), eligible_by_diagnosis=d[el].diagnosis.value_counts().to_dict(), eligible_residual=int(((d.go_pairs >= MIN_GO_PAIRS) & (d.failed_pairs >= MIN_F_PAIRS)).sum()))

def run(folder, mode=None, group=None):
    if mode == "--counts": return dict(counts_no_rt=counts(load(folder, group, counts=True)))
    rng = np.random.default_rng(SEED); S = load(folder, group, rng=np.random.default_rng(1) if mode == "--synthetic" else None)
    V, SL, G = {}, {}, {}
    for s, p in S.items():
        v, sl = person(p)
        if v: V[s], SL[s], G[s] = v, sl, p["diagnosis"]
    res = summarize(V, SL, rng); res["by_diagnosis"] = {}
    for g in sorted(set(G.values())):
        sub = [s for s in V if G[s] == g and "failed_minus_successful" in V[s]]
        if len(sub) >= 5:
            x = np.array([V[s]["failed_minus_successful"] for s in sub]); B = x[rng.integers(0, len(x), (NB, len(x)))].mean(1)
            res["by_diagnosis"][g] = dict(n=len(x), mean=r4(x.mean()), CI=[r4(np.quantile(B, .025)), r4(np.quantile(B, .975))])
    tests = dict(H22_supported=bool(res["failed_minus_successful"]["CI"][0] > 0), H22_contradicted=bool(res["failed_minus_successful"]["CI"][1] < 0),
                 H23_supported=bool(res["residual_after_failed"]["CI"][0] > 0), H23_contradicted=bool(res["residual_after_failed"]["CI"][1] < 0),
                 H24_supported=bool(res["pre_failed_minus_successful"]["CI"][1] < 0),
                 H25_supported=bool(res["slopes"]["lag1_failed"]["CI"][0] > 0), H25_full_reset=bool(res["slopes"]["lag1_failed"]["CI"][1] < 0.25 * res["slopes"]["lag1_go"]["estimate"]))
    return dict(synthetic=mode == "--synthetic", group=group or "all diagnoses except CONTROL", participants=len(S), participants_with_values=len(V), results=res, tests=tests,
                persons={s: dict(diagnosis=G[s], **{k: r4(x) for k, x in V[s].items()}) for s in sorted(V)})

if __name__ == "__main__":
    a = sys.argv[3:]; mode = next((x for x in a if x in ("--counts", "--synthetic")), None); group = next((x.split("=")[1] for x in a if x.startswith("--group=")), None)
    out = run(sys.argv[1], mode, group); json.dump(out, open(sys.argv[2], "w"), indent=1); print(json.dumps({k: v for k, v in out.items() if k != "persons"}, indent=1))
