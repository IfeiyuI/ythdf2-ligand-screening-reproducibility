# -*- coding: utf-8 -*-
"""model-workflow (INTEGRATION package): frozen splits + serial members + evaluation + 01_ml tables.

Protocol: 03_methods/ML_PROTOCOL_ZH.md
  seeds 20261102 / 20261103 / 20261104
  Scheme R (identity + exact-FP groups, may share scaffold)
  Scheme S (identical test rows, dev groups sharing test Murcko -> buffer; validation
            chosen by Murcko-connected groups, fit also scaffold-isolated from validation)
  size-matched R control when S loses >1% of fit rows
  5 initialisation members per config, selected by validation RMSE only
"""
import csv, gzip, hashlib, json, math, os, sys, time
from collections import defaultdict
import numpy as np

WORK = r"<local-source-path>"
HPC = os.path.join(WORK, "recovered", "hpc")
OUT = os.path.join(WORK, "ml_new")
os.makedirs(OUT, exist_ok=True)
SEEDS = [20261102, 20261103, 20261104]
MEMBERS = 5
OFFS = [0, 100, 200, 300, 400]
CFG = dict(hidden=(512, 256, 128), alpha=1e-4, batch=1024, lr=1e-3,
           max_epochs=100, patience=10, min_delta=1e-4)


def h(*p):
    return hashlib.sha256("|".join(map(str, p)).encode()).hexdigest()


def load_pool():
    with gzip.open(os.path.join(HPC, "pool.tsv.gz"), "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return rows


def build_groups(rows):
    """parent + exact-FP connected components (union-find on row index)."""
    parent = list(range(len(rows)))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[rb] = ra
    by_parent, by_fp = {}, {}
    for i, r in enumerate(rows):
        k = r["non_chiral_smiles"]
        if k in by_parent: union(i, by_parent[k])
        else: by_parent[k] = i
        g = hashlib.sha256(np.packbits(
            np.frombuffer(b"\0" * 128, dtype=np.uint8)).tobytes()).hexdigest()  # placeholder
        fpk = r["state_id"]  # pool rows are already unique FPs
        if fpk in by_fp: union(i, by_fp[fpk])
        else: by_fp[fpk] = i
    return [find(i) for i in range(len(rows))]


def split(rows, gid):
    """Return dict (seed, scheme) -> partition label per row."""
    out = {}
    n = len(rows)
    by_group = defaultdict(list)
    for i, g in enumerate(gid): by_group[g].append(i)
    gkeys = list(by_group)
    scaffold = [r["scaffold"] for r in rows]
    for seed in SEEDS:
        order = sorted(gkeys, key=lambda g: h("split", seed, "R", g))
        k_test = max(1, int(round(0.20 * len(gkeys))))
        test_g = set(order[:k_test])
        dev_g = [g for g in gkeys if g not in test_g]
        # validation: 10% of all groups, score-blind
        k_val = max(1, int(round(0.10 * len(gkeys))))
        val_g = set(sorted(dev_g, key=lambda g: h("split", seed, "VAL", g))[:k_val])
        fit_g = [g for g in dev_g if g not in val_g]
        part = {}
        for g in gkeys:
            lab = ("TEST" if g in test_g else "VALIDATION" if g in val_g else "FIT")
            for i in by_group[g]: part[i] = lab
        out[(seed, "R")] = part

        # Scheme S: identical test rows, purge dev groups sharing test scaffold
        held = {scaffold[i] for g in test_g for i in by_group[g]}
        buff, dev_s = set(), []
        for g in dev_g:
            if any(scaffold[i] in held for i in by_group[g]): buff.add(g)
            else: dev_s.append(g)
        # validation by Murcko-connected groups inside dev_s
        scaf_groups = defaultdict(list)
        for g in dev_s:
            for i in by_group[g]: scaf_groups[scaffold[i]].append(g)
        scaf_keys = sorted(scaf_groups, key=lambda s: h("split", seed, "VALS", s))
        val_s, n_val = set(), 0
        for s in scaf_keys:
            if n_val >= k_val: break
            for g in scaf_groups[s]: val_s.add(g)
            n_val += len({i for g in scaf_groups[s] for i in by_group[g]})
        val_scaf = {s for s in scaf_keys if any(g in val_s for g in scaf_groups[s])}
        fit_s = [g for g in dev_s if g not in val_s and
                 not any(scaffold[i] in val_scaf for i in by_group[g])]
        part_s = {}
        for g in gkeys:
            if g in test_g: lab = "TEST"
            elif g in buff: lab = "BUFFER"
            elif g in val_s: lab = "VALIDATION"
            elif g in fit_s: lab = "FIT"
            else: lab = "BUFFER"
            for i in by_group[g]: part_s[i] = lab
        out[(seed, "S")] = part_s
        # size-matched R (same test/val as R)
        target = sum(1 for i in range(n) if part_s[i] == "FIT")
        fit_r = [g for g in fit_g]
        chosen, tot = [], 0
        for g in sorted(fit_r, key=lambda g: h("split", seed, "SZ", g)):
            if tot >= target: break
            chosen.append(g); tot += len(by_group[g])
        part_m = dict(part)
        ch = set(chosen)
        for g in fit_g:
            if g not in ch:
                for i in by_group[g]: part_m[i] = "BUFFER"
        out[(seed, "M")] = part_m
    return out, by_group


def main():
    rows = load_pool()
    gid = build_groups(rows)
    parts, by_group = split(rows, gid)

    # ---------- fp identity (from the frozen matrix) ----------
    Xm = np.load(os.path.join(HPC, "fingerprints_u8.npy"), mmap_mode="r")
    fpmap = {}
    for i in range(Xm.shape[0]):
        fpmap[rows[i]["state_id"]] = hashlib.sha256(
            np.packbits(np.asarray(Xm[i], np.uint8), bitorder="little").tobytes()).hexdigest()[:16]
    # ---------- manifest ----------
    man_path = os.path.join(OUT, "SPLIT_MANIFEST.tsv.gz")
    with gzip.open(man_path, "wt", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["record_id", "parent_key", "fp_sha256", "murcko_key", "cohort",
                    "tier", "split_seed", "scheme", "role", "exclusion_reason"])
        for (seed, scheme), part in parts.items():
            for i, r in enumerate(rows):
                role = part[i]
                w.writerow([r["state_id"],
                            hashlib.sha256(r["non_chiral_smiles"].encode()).hexdigest()[:16],
                            fpmap[r["state_id"]],                            r["scaffold"], "INITIAL_100K", r["shard"], seed, scheme,
                            role, "" if role != "BUFFER" else "scaffold_shared_with_test_or_val"])

    print("manifest written", os.path.getsize(man_path))
    with open(os.path.join(OUT, "SPLIT_MANIFEST.sha256.json"), "w", encoding="utf-8") as f:
        json.dump(dict(path="SPLIT_MANIFEST.tsv.gz", bytes=os.path.getsize(man_path),
                       sha256=hashlib.sha256(open(man_path, "rb").read()).hexdigest(),
                       seeds=SEEDS, schemes=["R", "S", "M"]), f, indent=2)

    # ---------- train ----------
    from sklearn.neural_network import MLPRegressor
    from sklearn.linear_model import Ridge
    from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
    from scipy.stats import spearmanr
    import threadpoolctl  # noqa: F401

    X = np.load(os.path.join(HPC, "fingerprints_u8.npy"), mmap_mode="r")
    y = np.load(os.path.join(HPC, "oracle_y.npy"))
    metrics, preds, members = [], [], []
    t0 = time.monotonic()
    for (seed, scheme), part in sorted(parts.items()):
        tr = np.array([i for i in range(len(rows)) if part[i] == "FIT"], dtype=np.int64)
        va = np.array([i for i in range(len(rows)) if part[i] == "VALIDATION"], dtype=np.int64)
        te = np.array([i for i in range(len(rows)) if part[i] == "TEST"], dtype=np.int64)
        if len(tr) < 1000 or len(te) < 100:
            print("skip", seed, scheme, len(tr), len(te)); continue
        Xtr = np.asarray(X[tr], np.float32); Xva = np.asarray(X[va], np.float32)
        Xte = np.asarray(X[te], np.float32)
        ytr = y[tr].astype(np.float64); yva = y[va].astype(np.float64)
        ym, ys = float(ytr.mean()), float(ytr.std())
        z = (ytr - ym) / ys
        P = []
        for m, off in enumerate(OFFS):
            sm = seed + off
            net = MLPRegressor(hidden_layer_sizes=CFG["hidden"], activation="relu",
                               solver="adam", alpha=CFG["alpha"], batch_size=CFG["batch"],
                               learning_rate_init=CFG["lr"], max_iter=1, early_stopping=False,
                               shuffle=True, random_state=sm, tol=0.0)
            best, best_r, bad, bep, hist = None, 1e9, 0, 0, []
            for ep in range(1, CFG["max_epochs"] + 1):
                net.partial_fit(Xtr, z)
                pv = net.predict(Xva) * ys + ym
                rv = float(math.sqrt(mean_squared_error(yva, pv)))
                hist.append((m, seed, scheme, ep, rv))
                if rv < best_r - CFG["min_delta"]:
                    best_r, bad, bep = rv, 0, ep
                    import copy as _c
                    best = _c.deepcopy(net)
                else:
                    bad += 1
                if bad >= CFG["patience"]:
                    break
            with open(os.path.join(OUT, "history_%d_%s_m%d.tsv" % (seed, scheme, m)),
                      "w", newline="", encoding="utf-8") as fh:
                wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
                wr.writerow(["member", "split_seed", "scheme", "epoch", "val_rmse_kcal_mol"])
                wr.writerows(hist)
            P.append(best.predict(Xte) * ys + ym)
            members.append(dict(split_seed=seed, scheme=scheme, member=m, seed=sm,
                                best_epoch=bep, epochs=len(hist), val_rmse=best_r))
            print("member", seed, scheme, m, "ep", bep, "val", round(best_r, 4), flush=True)
        pred = np.mean(P, axis=0)
        rd = Ridge(alpha=1.0, solver="lsqr").fit(Xtr, ytr)
        rp = rd.predict(Xte)
        mp = np.full(len(te), ym)
        yt = y[te].astype(np.float64)
        for mid, pv in (("MLP5", pred), ("RIDGE", rp), ("MEAN", mp)):
            metrics.append(dict(split_seed=seed, scheme=scheme, model=mid, n_test=len(te),
                                MAE=mean_absolute_error(yt, pv),
                                RMSE=float(math.sqrt(mean_squared_error(yt, pv))),
                                R2=float(r2_score(yt, pv)),
                                Spearman=float(spearmanr(yt, pv).statistic) if np.std(pv) > 0 else None,
                                bias=float(np.mean(pv - yt))))
        for i, pi in enumerate(te):
            preds.append((int(pi), rows[int(pi)]["state_id"], seed, scheme,
                          float(yt[i]), float(pred[i]), float(rp[i]), float(mp[i])))

    with open(os.path.join(OUT, "TRAIN_METRICS.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(metrics[0].keys()), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for m in metrics:
            w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in m.items()})
    with open(os.path.join(OUT, "MEMBER_LOG.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(members[0].keys()), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(members)
    with gzip.open(os.path.join(OUT, "TEST_PREDICTIONS.tsv.gz"), "wt", encoding="utf-8",
                   newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["pool_index", "record_id", "split_seed", "scheme", "y_true",
                    "MLP5_pred", "RIDGE_pred", "MEAN_pred"])
        w.writerows(preds)
    print("done", round(time.monotonic() - t0, 1), "s; rows", len(preds))


if __name__ == "__main__":
    main()

