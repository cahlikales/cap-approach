#!/usr/bin/env python3
"""
Capacitive coarse approach for a Nanonis STM, driven by the per-step change of the
lock-in signal (the "derivative" you watch by eye).

Bias modulation (e.g. 1 V, 500 Hz) gives a capacitive current in one lock-in channel.
After each block of coarse steps the script computes

    k  = signal change per step (local slope, sign-adjusted so approach = positive)
    R  = k / k_far          how many times faster the signal changes than at the start
    D  = k / (dk/dn)        "doubling distance": steps over which k grows by e
                            (for k ~ 1/d^m this is d/m, i.e. <= the real distance for m >= 1)

Two modes, chosen automatically:

  UNKNOWN sample (no reference): full speed while R < slow_ratio, then the block shrinks
      as R grows, never larger than a fraction of D; stops at R >= stop_ratio, confirmed by
      one more point taken with min_block steps (no confirmation if R is clearly past the line).
      Works on any sample, stops a bit higher. Tune stop_ratio on your own samples with `report`.

  KNOWN sample (reference from an earlier approach on the same tip + sample): k is looked
      up in the recorded k-vs-remaining-steps profile, so the script knows the remaining
      distance and goes fast and close. If the live data stop matching the reference it
      falls back to UNKNOWN mode by itself.

Finishing (`finish` in the config):
  "script"  : modulation off, then a step-and-check final approach with the Z controller.
              The script then knows the exact contact step count and SAVES/UPDATES the
              reference for this sample automatically -> every approach teaches the next one.
  "nanonis" : modulation off, start the Nanonis Auto-Approach (asks first by default).
              To learn from it later: `learn LOG --final-steps N`.
  "none"    : just stop.

Commands
  python cap_approach.py list-signals
  python cap_approach.py run --config approach.toml [--sample Au111_A]
  python cap_approach.py report cap_log_....csv --contact-steps N   # what R / k you had vs distance
  python cap_approach.py learn  cap_log_....csv --contact-steps N --sample Au111_A
  python cap_approach.py record-retract --config approach.toml --sample Au111_A   # from tunnelling

Needs: Python 3.8+, numpy, nanonis-spm (and tomli on Python < 3.11).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import socket
import sys
import time
from dataclasses import asdict, dataclass, fields

import numpy as np

DIRECTIONS = {"X+": 0, "X-": 1, "Y+": 2, "Y-": 3, "Z+": 4, "Z-": 5}
OPPOSITE = {"X+": "X-", "X-": "X+", "Y+": "Y-", "Y-": "Y+", "Z+": "Z-", "Z-": "Z+"}


# --------------------------------------------------------------------------- config
@dataclass
class Config:
    host: str = "127.0.0.1"
    port: int = 6501
    direction: str = "Z-"            # coarse direction toward the sample
    motor_group: int = 0
    signal_name: str = "LI Demod 1 Y (A)"   # a channel of the lock-in demodulator to use (X or Y)
    signal_index: int = -1
    use_magnitude: bool = True       # read X and Y of that demodulator and use sqrt(X^2+Y^2):
                                     # independent of the lock-in phase and of which channel is shown
    min_signal: float = 1e-11        # abort if the lock-in signal is smaller (modulation not reaching?)
    min_far_change_sigma: float = 10.0  # abort if the first far_span steps change the signal by less
                                        # than this many noise sigmas (dead / wrong signal)
    sample: str = ""                 # sample name -> reference file references/<sample>.json
    reference_dir: str = "references"
    log_dir: str = "logs"

    # lock-in
    manage_lockin: bool = True       # set amp/freq, modulator on at start, OFF before finishing
    modulator: int = 1
    mod_amp: float = 1.0
    mod_freq_Hz: float = 500.0
    settle_s: float = 1.0            # wait after each block (vibrations + ~5 lock-in time constants)
    n_avg: int = 5                   # reads averaged per point
    baseline_reads: int = 15
    correct_drift: bool = False      # baseline is short; a noisy drift estimate extrapolated over a long
                                     # run does more harm than good. Slopes are local anyway.

    # stepping
    start_block: int = 50
    max_block: int = 500
    min_block: int = 10
    max_total_steps: int = 30000
    slope_min_span: int = 60         # local slope uses the last points spanning >= this many steps
    far_span: int = 1000             # k_far = slope over the first this-many steps of the run

    # UNKNOWN-sample mode (derivative only)
    slow_ratio: float = 1.5          # start slowing down when k > slow_ratio * k_far
    stop_ratio: float = 3.0          # stop when k >= stop_ratio * k_far   (tune with `report`)
    slow_power: float = 2.0          # block = max_block * (slow_ratio / R)^slow_power
    doubling_fraction: float = 0.3   # block <= this * D (doubling distance)
    accel_factor: float = 3.0        # k jumped by > this factor in one block -> next block = min_block

    # KNOWN-sample mode (reference)
    ref_safety: float = 1.2          # look up the reference with k * ref_safety (-> shorter distance)
    ref_near_factor: float = 2.0     # use the reference only once k > this x its far-field slope: far
                                     # away the curve is not reproducible between runs (bumps, +-30%)
    approach_fraction: float = 0.4   # block = fraction * estimated remaining steps
    stop_margin_steps: int = 60      # stop when estimated remaining < this
    mismatch_check: bool = True      # fall back to UNKNOWN mode if live data disagree with reference
    ref_new_weight: float = 0.5      # learning: weight of the newest landing in the running average

    confirm_stop: int = 2            # stop condition must hold this many points in a row; the
                                     # confirming points are taken with min_block steps
    clear_stop_factor: float = 1.5   # UNKNOWN mode: R >= this x stop_ratio, with the previous R already
                                     # >= slow_ratio, stops at once (no confirmation). 0 = always confirm

    # finishing
    finish: str = "script"           # "script", "nanonis", "none"
    ask_before_finish: bool = True
    final_steps_per_cycle: int = 2   # coarse steps per Z-check cycle; must be well below one Z range
    final_max_steps: int = 3000
    z_settle_s: float = 3.0          # max wait for Z to extend / lock in each cycle
    record_final: bool = True        # read the lock-in (modulation on ONLY while Z is withdrawn) in each
                                     # final cycle, so the learned reference reaches down to contact
    learn_on_contact: bool = True    # save/update the sample reference after a scripted landing

    # safety
    current_limit_A: float = 2e-9    # |current| above this during the coarse part -> abort (needs DC bias)
    jump_sigma: float = 30.0         # one-block signal jump > this x noise AND 10x steepest so far -> abort

    def validate(self):
        if self.direction not in DIRECTIONS:
            raise ValueError("Set 'direction' to the coarse direction toward the sample: "
                             + ", ".join(DIRECTIONS))
        if not self.signal_name and self.signal_index < 0:
            raise ValueError("Set 'signal_name' (see list-signals)")
        if not (self.ref_near_factor >= 1):
            raise ValueError("ref_near_factor must be >= 1")
        if self.finish not in ("script", "nanonis", "none"):
            raise ValueError("finish must be script, nanonis or none")
        if not (1 <= self.min_block <= self.start_block <= self.max_block <= 65535):
            raise ValueError("need 1 <= min_block <= start_block <= max_block <= 65535")
        if not (1 < self.slow_ratio < self.stop_ratio):
            raise ValueError("need 1 < slow_ratio < stop_ratio")
        if not (0 < self.approach_fraction <= 0.6):
            raise ValueError("approach_fraction should be in (0, 0.6]")


def load_config(path, overrides):
    data = {}
    if path:
        try:
            import tomllib                      # Python 3.11+
        except ModuleNotFoundError:
            try:
                import tomli as tomllib         # older Python: pip install tomli
            except ModuleNotFoundError:
                raise SystemExit("Python < 3.11: run  python -m pip install tomli")
        with open(path, "rb") as f:
            data = tomllib.load(f)
    known = {f.name for f in fields(Config)}
    bad = set(data) - known
    if bad:
        raise ValueError(f"Unknown config keys: {sorted(bad)}")
    data.update({k: v for k, v in overrides.items() if v is not None})
    return Config(**data)


# ------------------------------------------------------------------------ helpers
def local_slope(n, S, min_span):
    """Slope dS/dn over the most recent points spanning at least min_span steps (>= 2 points)."""
    n = np.asarray(n, float)
    S = np.asarray(S, float)
    if len(n) < 2:
        return math.nan
    k = 2
    while k < len(n) and n[-1] - n[-k] < min_span:
        k += 1
    return float(np.polyfit(n[-k:], S[-k:], 1)[0])


def doubling_distance(mid_n, kvals, k_noise, npts=3):
    """D = k / (dk/dn) from a fit of ln k vs n over the last npts slope values that are
    clearly above noise. Returns inf if k is not growing."""
    m = np.asarray(mid_n[-npts:], float)
    k = np.asarray(kvals[-npts:], float)
    good = k > 3 * k_noise
    if good.sum() < npts:
        return math.inf
    a = np.polyfit(m[good], np.log(k[good]), 1)[0]
    return 1.0 / a if a > 0 else math.inf


def _pav_decreasing(y, w):
    blocks = []
    for yi, wi in zip(y, w):
        blocks.append([yi, wi, 1])
        while len(blocks) > 1 and blocks[-2][0] < blocks[-1][0]:
            v2, w2, c2 = blocks.pop()
            v1, w1, c1 = blocks.pop()
            blocks.append([(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2, c1 + c2])
    out = []
    for v, _, c in blocks:
        out += [v] * c
    return np.array(out)


# ---------------------------------------------------------------------- reference
@dataclass
class Reference:
    """Approach slope k (signal change per step toward the sample, sign-adjusted, positive)
    vs remaining steps to contact, for one tip + sample. Non-increasing in remaining."""
    remaining: list
    slope: list
    sign: int
    k_far: float
    signal_name: str = ""
    mod_amp: float = 0.0
    mod_freq_Hz: float = 0.0
    source: str = ""
    created: str = ""

    @classmethod
    def from_points(cls, remaining, S, sign=0, n_bins=30, **meta):
        rem = np.asarray(remaining, float)
        S = np.asarray(S, float)
        o = np.argsort(rem)
        rem, S = rem[o], S[o]
        keep = np.r_[True, np.diff(rem) > 0]
        rem, S = rem[keep], S[keep]
        if len(rem) < 6:
            raise ValueError("Too few points for a reference")
        if not sign:
            sign = 1 if np.polyfit(rem, S, 1)[0] < 0 else -1   # signal grows toward contact -> +
        # slope in log-spaced bins of remaining distance: linear fit of S vs remaining over the
        # points in each bin (uses all points; much less noisy than point-to-point differences)
        lo = max(rem[rem > 0].min(), 1.0)
        edges = np.geomspace(lo * 0.999, rem.max() * 1.001, n_bins + 1)
        rc, kc, wc = [], [], []
        for a_, b_ in zip(edges[:-1], edges[1:]):
            sel = (rem >= a_) & (rem < b_)
            # widen tiny bins to at least 3 points (neighbours on both sides)
            idx = np.where(sel)[0]
            if len(idx) == 0:
                continue
            if len(idx) < 3:
                c = int(idx.mean())
                idx = np.arange(max(c - 1, 0), min(c + 2, len(rem)))
            if len(idx) < 3 or np.ptp(rem[idx]) <= 0:
                continue
            slope = -np.polyfit(rem[idx], S[idx], 1)[0] * sign
            rc.append(float(np.exp(np.mean(np.log(np.maximum(rem[idx], 0.5))))))
            kc.append(float(slope))
            wc.append(float(np.ptp(rem[idx]) ** 2 * len(idx)))   # weight ~ slope precision
        o = np.argsort(rc)
        rc = [rc[j] for j in o]
        kc = [kc[j] for j in o]
        wc = [wc[j] for j in o]
        kc = _pav_decreasing(np.array(kc), np.array(wc))
        k_far = float(kc[-1])
        return cls(remaining=rc, slope=[float(x) for x in kc], sign=int(sign), k_far=k_far,
                   created=time.strftime("%Y-%m-%d %H:%M"), **meta)

    def remaining_for(self, k):
        """Remaining steps where the reference reaches slope k. Below the whole profile -> the
        largest recorded distance (we are at least that far). Above it -> extrapolated closer."""
        if not math.isfinite(k):
            return math.nan
        r = np.array(self.remaining)
        kk = np.array(self.slope)
        if k <= kk[-1]:
            return float(r[-1])
        if k >= kk[0]:
            return float(r[0] * kk[0] / k)
        i = int(np.where(kk >= k)[0].max())
        if kk[i] == kk[i + 1]:
            return float(r[i])
        f = (kk[i] - k) / (kk[i] - kk[i + 1])
        return float(np.exp(np.log(r[i]) + f * (np.log(r[i + 1]) - np.log(r[i]))))

    def merged_with(self, old: "Reference", new_weight=0.5, out=print) -> "Reference":
        """Combine this (new) curve with the stored one:
        * where both have data: running average, k = w*k_new + (1-w)*k_old (w = new_weight, so
          older landings fade out as 1/2, 1/4, 1/8 ...), unless they disagree by more than 2x
          in which case the new curve is taken and a warning is printed;
        * outside the new curve's range (typically closer to contact than this run reached):
          the old points are kept, so near-contact knowledge is never lost."""
        if old.signal_name and self.signal_name and not same_demod(old.signal_name, self.signal_name):
            return self
        if old.sign != self.sign and old.signal_name == self.signal_name:
            return self       # same reading but opposite direction: something changed, start over
        r_new = np.array(self.remaining, float)
        k_new = np.array(self.slope, float)
        r_old = np.array(old.remaining, float)
        k_old = np.array(old.slope, float)
        lo, hi = r_new.min(), r_new.max()
        inside = (r_new >= r_old.min()) & (r_new <= r_old.max())
        k_avg = k_new.copy()
        averaged = 0
        if inside.any() and len(r_old) >= 2:
            k_old_at = np.exp(np.interp(np.log(r_new[inside]), np.log(r_old),
                                        np.log(np.maximum(k_old, 1e-300))))
            ratio = np.median(k_new[inside] / k_old_at)
            if 0.5 <= ratio <= 2.0:
                k_avg[inside] = new_weight * k_new[inside] + (1 - new_weight) * k_old_at
                averaged = int(inside.sum())
            else:
                out(f"WARNING: this landing's curve differs from the stored one by {ratio:.2f}x "
                    "(tip or sample changed?). Using the new curve without averaging.")
        kept = [(r, k) for r, k in zip(r_old, k_old) if r < 0.9 * lo or r > 1.1 * hi]
        pts = sorted(list(zip(r_new, k_avg)) + kept)
        kk = _pav_decreasing(np.array([p[1] for p in pts]), np.ones(len(pts)))
        return Reference(remaining=[float(p[0]) for p in pts], slope=[float(x) for x in kk],
                         sign=self.sign, k_far=self.k_far, signal_name=self.signal_name,
                         mod_amp=self.mod_amp, mod_freq_Hz=self.mod_freq_Hz,
                         source=f"{self.source}; averaged {averaged} points with the previous "
                                f"reference, kept {len(kept)} of its points outside this run's range",
                         created=self.created)

    def save(self, path):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        with open(path, "w") as f:
            json.dump(asdict(self), f, indent=1)

    @classmethod
    def load(cls, path):
        with open(path) as f:
            return cls(**json.load(f))


def ref_path(cfg, sample=None):
    return os.path.join(cfg.reference_dir, f"{sample or cfg.sample}.json")


XY_RE = re.compile(r"^(.*?)\s+([XY])\s*(\(.*\))?\s*$")


def demod_base(name):
    """'LI Demod 1 Y (A)' -> 'LI Demod 1'; anything else -> the name itself."""
    m = XY_RE.match(name.strip())
    return m.group(1) if m else name.strip()


def signal_key(cfg):
    """How the signal is identified in reference files."""
    return f"|{demod_base(cfg.signal_name)}|" if cfg.use_magnitude else cfg.signal_name


def same_demod(a, b):
    return demod_base(a.strip("|")) == demod_base(b.strip("|"))


# --------------------------------------------------------------------- instrument
class NanonisError(RuntimeError):
    pass


class Abort(RuntimeError):
    pass


class Nanonis:
    """Thin wrapper over nanonis-spm (official SPECS package, TCP interface)."""

    def __init__(self, host, port):
        import nanonis_spm
        self.sock = socket.create_connection((host, port), timeout=60)
        self.nn = nanonis_spm.Nanonis(self.sock)
        self.idx = None

    def _call(self, name, *args):
        res = getattr(self.nn, name)(*args)
        if not res:
            raise NanonisError(f"{name}: no response")
        if res[0]:
            raise NanonisError(f"{name}: {res[0]}")
        return res[2]

    def signal_names(self):
        return list(self._call("Signals_NamesGet")[2])

    def resolve_signal(self, name, index=-1, magnitude=False):
        """Select the signal to read. With magnitude=True, the X and Y channels of the same
        lock-in demodulator are both read and sqrt(X^2+Y^2) is returned (phase independent)."""
        names = self.signal_names()
        self.pair = None
        if index >= 0:
            name = names[index]
        hits = [i for i, s in enumerate(names) if s.strip() == name.strip()]
        if not hits:
            raise NanonisError(f"Signal '{name}' not found; run list-signals")
        self.idx = hits[0]
        m = XY_RE.match(name.strip())
        if magnitude and m:
            base, unit = m.group(1), (m.group(3) or "")
            want = [f"{base} X {unit}".strip(), f"{base} Y {unit}".strip()]
            idx = [next((i for i, s in enumerate(names) if s.strip() == w), None) for w in want]
            if None in idx:
                raise NanonisError(f"Could not find both {want[0]!r} and {want[1]!r} for the magnitude")
            self.pair = idx
            return f"sqrt(X^2+Y^2) of {base} (signals {idx[0]} and {idx[1]})"
        return names[self.idx]

    def read(self, n_avg):
        if self.pair:
            vals = []
            for _ in range(n_avg):
                out = self._call("Signals_ValsGet", list(self.pair), 1)[1]
                x, y = [float(v[0] if isinstance(v, (tuple, list)) else v) for v in out]
                vals.append(math.hypot(x, y))
            return float(np.mean(vals))
        v = np.array([self._call("Signals_ValGet", self.idx, 1)[0] for _ in range(n_avg)], float)
        return float(v.mean())

    def current(self):
        return float(self._call("Current_Get")[0])

    def withdraw(self):
        self._call("ZCtrl_Withdraw", 1, 30000)

    def zctrl(self, on):
        self._call("ZCtrl_OnOffSet", 1 if on else 0)

    def z(self):
        return float(self._call("ZCtrl_ZPosGet")[0])

    def z_limits(self):
        hi, lo = self._call("ZCtrl_LimitsGet")
        return float(hi), float(lo)

    def setpoint(self):
        return float(self._call("ZCtrl_SetpntGet")[0])

    def lockin_setup(self, mod, amp, freq):
        self._call("LockIn_ModAmpSet", mod, amp)
        self._call("LockIn_ModPhasFreqSet", mod, freq)

    def lockin_on(self, mod, on):
        self._call("LockIn_ModOnOffSet", mod, 1 if on else 0)

    def lockin_is_on(self, mod):
        return bool(self._call("LockIn_ModOnOffGet", mod)[0])

    def move(self, direction, steps, group):
        self._call("Motor_StartMove", DIRECTIONS[direction], int(steps), group, 1)

    def stop_motor(self):
        try:
            self._call("Motor_StopMove")
        except Exception:
            pass

    def start_auto_approach(self):
        self._call("AutoApproach_Open")
        self._call("AutoApproach_OnOffSet", 1)

    def close(self):
        try:
            self.sock.close()
        except Exception:
            pass


# ---------------------------------------------------------------------- approach
LOG_FIELDS = ["t_s", "total_steps", "block", "signal", "signal_corr", "current_A", "k", "R",
              "D", "r_ref", "mode", "note"]


def _f(x):
    return f"{x:.6g}" if isinstance(x, float) and math.isfinite(x) else ("" if isinstance(x, float) else x)


def _ask(prompt):
    return input(prompt + " [y/N] ").strip().lower() == "y"


def run(cfg: Config, inst, out=print, ask=_ask, on_row=None):
    """on_row(row): optional callback with every logged point (for live plots)."""
    cfg.validate()
    os.makedirs(cfg.log_dir, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    log_path = os.path.join(cfg.log_dir, f"cap_log_{cfg.sample or 'nosample'}_{stamp}.csv")
    i = 1
    while os.path.exists(log_path):
        log_path = os.path.join(cfg.log_dir, f"cap_log_{cfg.sample or 'nosample'}_{stamp}_{i}.csv")
        i += 1
    ref = None
    if cfg.sample and os.path.exists(ref_path(cfg)):
        ref = Reference.load(ref_path(cfg))
        key = signal_key(cfg)
        if ref.signal_name and ref.signal_name != key:
            if same_demod(ref.signal_name, key):
                out(f"Note: reference recorded on '{ref.signal_name}', now reading '{key}' (same "
                    "demodulator). Using it; the mismatch check will catch a phase difference.")
            else:
                out(f"Reference was recorded on '{ref.signal_name}', not '{key}': ignoring it.")
                ref = None
        if ref and ref.mod_amp and (abs(ref.mod_amp - cfg.mod_amp) > 1e-6
                              or abs(ref.mod_freq_Hz - cfg.mod_freq_Hz) > 1e-3):
            out("Reference was recorded with a different modulation: ignoring it.")
            ref = None
    mode = "KNOWN" if ref else "UNKNOWN"
    out(f"Mode: {mode}" + (f" (reference {ref_path(cfg)}, {ref.created}, "
                           f"{ref.remaining[0]:.0f}-{ref.remaining[-1]:.0f} steps)" if ref else
                           f"  stop at R >= {cfg.stop_ratio}"))

    rows = []
    logf = open(log_path, "w", newline="")
    wr = csv.DictWriter(logf, LOG_FIELDS)
    wr.writeheader()
    total = 0
    result = dict(status="?", reason="", total_steps=0, log=log_path, contact_steps=None)
    t_start = time.monotonic()

    try:
        name = inst.resolve_signal(cfg.signal_name, cfg.signal_index, magnitude=cfg.use_magnitude)
        out(f"Signal: {name}")
        inst.withdraw()
        if cfg.manage_lockin:
            inst.lockin_setup(cfg.modulator, cfg.mod_amp, cfg.mod_freq_Hz)
            inst.lockin_on(cfg.modulator, True)
        if not inst.lockin_is_on(cfg.modulator):
            raise Abort("Lock-in modulator is off.")
        time.sleep(3 * cfg.settle_s)
        for _ in range(3):                    # discard the first readings after switching on
            inst.read(1)

        # baseline: level, noise (robust) and drift
        tb, sb = [], []
        for _ in range(cfg.baseline_reads):
            sb.append(inst.read(cfg.n_avg))
            tb.append(time.monotonic() - t_start)
        tb, sb = np.array(tb), np.array(sb)
        if np.any(np.sign(sb) != np.sign(np.median(sb))):
            out("WARNING: the signal changed sign during the baseline (lock-in still settling?)")
        level = float(np.median(np.abs(sb)))
        if level < cfg.min_signal:
            raise Abort(f"Lock-in signal is only {level:.3g} (< min_signal {cfg.min_signal:.3g}). "
                        "Is the modulation reaching the sample, and is this the right channel?")
        # robust: noise from the median absolute successive difference (ignores drift and a few
        # glitchy readings), drift from the median of pairwise slopes
        dif = np.diff(sb)
        sigma = float(1.4826 * np.median(np.abs(dif - np.median(dif))) / math.sqrt(2))
        if not sigma > 0:
            sigma = float(np.std(dif) / math.sqrt(2))
        d_fit = float(np.median(dif / np.diff(tb)))
        drift = float(d_fit) if cfg.correct_drift else 0.0
        if not sigma > 0:
            raise Abort("Baseline noise is zero: wrong signal?")
        out(f"Baseline noise {sigma:.3g}, drift {d_fit:.3g}/s ({'corrected' if cfg.correct_drift else 'not corrected'})")

        sign = 0              # always measured from this run's far field, never taken on trust
        ref_key_same = bool(ref) and ref.signal_name == signal_key(cfg)
        k_far = None
        far_block = cfg.start_block
        kvals, kmid = [], []
        r_hist = []           # (total, r_ref) for the mismatch check
        below = 0
        prev_s = None
        steepest = 0.0
        next_min = False

        while True:
            # ---------------- choose block
            note = ""
            if k_far is None:                       # still measuring the far-field slope
                block = far_block
                far_block = min(2 * far_block, 200)
                if rows and mode == "KNOWN" and math.isfinite(rows[-1]["r_ref"]):
                    block = max(cfg.min_block, min(block, int(cfg.approach_fraction * rows[-1]["r_ref"])))
            else:
                block = far_block
                last = rows[-1]
                R, D, r_ref = last["R"], last["D"], last["r_ref"]
                if mode == "KNOWN" and math.isfinite(r_ref):
                    block = int(cfg.approach_fraction * r_ref)
                else:
                    if math.isfinite(R) and R > cfg.slow_ratio:
                        block = int(cfg.max_block * (cfg.slow_ratio / R) ** cfg.slow_power)
                    else:
                        block = cfg.max_block
                if math.isfinite(D):
                    block = min(block, int(cfg.doubling_fraction * D))
                block = min(block, 2 * max(rows[-1]["block"], cfg.min_block))   # grow at most x2
                if next_min:
                    block, note = cfg.min_block, "accel"
                if below:                           # stop condition met once: confirm with a small step
                    block, note = cfg.min_block, "confirm"
                block = int(np.clip(block, cfg.min_block, cfg.max_block))
                far_block = block
            block = min(block, cfg.max_total_steps - total)
            if block <= 0:
                raise Abort("max_total_steps reached without a stop condition")

            # ---------------- step and measure
            inst.move(cfg.direction, block, cfg.motor_group)
            total += block
            time.sleep(cfg.settle_s)
            s = inst.read(cfg.n_avg)
            t = time.monotonic() - t_start
            sc = s - drift * t
            cur = inst.current()
            if abs(cur) > cfg.current_limit_A:
                inst.withdraw()
                raise Abort(f"current {cur:.3g} A during coarse approach: contact? withdrawn")
            if prev_s is not None:
                ch = abs(sc - prev_s)
                if len(rows) >= 3 and ch > cfg.jump_sigma * sigma and ch / block > 10 * steepest:
                    inst.withdraw()
                    raise Abort(f"signal jumped by {sc - prev_s:.3g}: contact? withdrawn")
                steepest = max(steepest, ch / block)
            prev_s = sc

            hn = [r["total_steps"] for r in rows] + [total]
            hs = [r["signal_corr"] for r in rows] + [sc]

            # far-field slope from the first far_span steps
            if k_far is None and total >= cfg.far_span and len(hn) >= 4:
                # median of the block-to-block slopes (first block skipped): one glitchy reading
                # cannot spoil it, unlike a straight-line fit
                hn_a, hs_a = np.array(hn, float), np.array(hs, float)
                kf = float(np.median(np.diff(hs_a[1:]) / np.diff(hn_a[1:])))
                k_noise_far = 3 * sigma / max(total, 1)
                change = abs(kf) * (hn_a[-1] - hn_a[1])
                if change < cfg.min_far_change_sigma * sigma:
                    raise Abort(f"The signal hardly changes while walking ({change:.3g} over "
                                f"{hn_a[-1] - hn_a[1]:.0f} steps, noise {sigma:.3g}). Wrong channel, "
                                "modulation off, or the motor is not moving?")
                if not sign:
                    sign = 1 if kf > 0 else -1
                    if abs(kf) < k_noise_far:
                        out("WARNING: no clear signal change over the first steps; assuming the "
                            "signal rises on approach. Set the sign if this is wrong.")
                k_far = max(kf * sign, k_noise_far)
                note = f"k_far={k_far:.3g}/step sign={'+' if sign > 0 else '-'}"
                if ref and ref_key_same and ref.sign != sign:
                    out("WARNING: the signal moves the opposite way to the reference (phase changed?). "
                        "Ignoring the reference for this run.")
                    ref, mode = None, "UNKNOWN"
                    note += " sign differs from reference -> UNKNOWN mode"

            k = local_slope(hn, hs, cfg.slope_min_span) * (sign or 1)
            k_noise = 2 * sigma / max(block, 1)
            kvals.append(k)
            kmid.append(total - block / 2)
            D = doubling_distance(kmid, kvals, k_noise)
            R = k / k_far if k_far else math.nan
            r_ref = ref.remaining_for(max(k, 0.0) * cfg.ref_safety) if (ref and mode == "KNOWN") else math.nan
            # far from the surface the curve is not reproducible between runs: use it only close in
            if math.isfinite(r_ref) and max(k, 0.0) * cfg.ref_safety < cfg.ref_near_factor * ref.k_far:
                r_ref = math.nan
            # Past the closest point the reference covers: the reference knows nothing closer, so
            # continue with the derivative (UNKNOWN) rules instead of stopping. KNOWN mode can
            # therefore never stop further out than UNKNOWN mode would.
            if (mode == "KNOWN" and math.isfinite(r_ref) and ref.remaining[0] > cfg.stop_margin_steps
                    and max(k, 0.0) * cfg.ref_safety >= ref.slope[0]):
                mode = "UNKNOWN"
                r_ref = math.nan
                note += " past the closest reference point -> derivative rules"

            # accel guard
            next_min = (len(kvals) >= 2 and kvals[-2] > 3 * k_noise
                        and k > cfg.accel_factor * kvals[-2])

            # mismatch check (KNOWN mode): the estimate must shrink roughly as fast as we walk
            if mode == "KNOWN" and math.isfinite(r_ref):
                r_hist.append((total, r_ref))
                nn_, rr_ = np.array(r_hist[-5:]).T
                if cfg.mismatch_check and len(r_hist) >= 5 and rr_.max() < 0.7 * ref.remaining[-1]:
                    walked = nn_[-1] - nn_[0]
                    if walked > 0:
                        rate = -(rr_[-1] - rr_[0]) / walked
                        if not (0.25 < rate < 4.0):
                            mode = "UNKNOWN"
                            note += f" reference mismatch (rate {rate:.2f}) -> UNKNOWN mode"

            row = dict(t_s=t, total_steps=total, block=block, signal=s, signal_corr=sc, current_A=cur,
                       k=k, R=R, D=D, r_ref=r_ref, mode=mode, note=note.strip())
            rows.append(row)
            wr.writerow({kk: _f(v) for kk, v in row.items()})
            logf.flush()
            if on_row:
                on_row(row)
            out(f"[{t:6.0f}s] steps={total:6d} (+{block:3d}) {mode[0]} k={k:+.3g} R={R:5.2f} "
                f"D={D:8.0f} " + (f"r_ref={r_ref:6.0f} " if math.isfinite(r_ref) else "") + note)

            # ---------------- stop
            by_ref = mode == "KNOWN" and math.isfinite(r_ref)
            if by_ref:
                stop = r_ref < cfg.stop_margin_steps
            else:
                stop = math.isfinite(R) and R >= cfg.stop_ratio
            # unambiguous crossing (R well past the stop line, coming from the slow-down zone,
            # not an isolated spike from the far field): confirming would only cost distance
            prev_R = rows[-2]["R"] if len(rows) >= 2 else math.nan
            clear = (stop and not by_ref and cfg.clear_stop_factor > 0
                     and R >= cfg.clear_stop_factor * cfg.stop_ratio
                     and math.isfinite(prev_R) and prev_R >= cfg.slow_ratio)
            below = below + 1 if stop else 0
            if below >= cfg.confirm_stop or clear:
                result.update(status="stopped", reason=(f"est. {r_ref:.0f} steps left" if by_ref
                                                        else f"R = {R:.2f} >= {cfg.stop_ratio}"
                                                        + (" (clear, not confirmed)" if clear and
                                                           below < cfg.confirm_stop else "")))
                break
    except KeyboardInterrupt:
        inst.stop_motor()
        result.update(status="interrupted", reason="Ctrl-C")
    except Abort as e:
        inst.stop_motor()
        result.update(status="aborted", reason=str(e))
    finally:
        result["total_steps"] = total
        if cfg.manage_lockin:
            try:
                inst.lockin_on(cfg.modulator, False)
                out("Modulation OFF.")
            except Exception as e:  # noqa: BLE001
                out(f"WARNING: could not switch the modulation off: {e}")
        logf.close()

    out(f"Coarse part: {result['status']} after {total} steps ({result['reason']}). Log: {log_path}")
    if result["status"] != "stopped" or cfg.finish == "none":
        return result

    if cfg.manage_lockin and inst.lockin_is_on(cfg.modulator):
        out("Modulation still on: not finishing.")
        return result
    if cfg.ask_before_finish and not ask(f"Finish with {cfg.finish} final approach?"):
        return result

    if cfg.finish == "nanonis":
        inst.start_auto_approach()
        out(f"Nanonis Auto-Approach started. To learn from it: learn {log_path} "
            f"--final-steps <steps it took> --sample <name>")
        return result

    def record(steps, signal):
        t = time.monotonic() - t_start
        row = dict(t_s=t, total_steps=total + steps, block=cfg.final_steps_per_cycle, signal=signal,
                   signal_corr=signal - drift * t, current_A=math.nan, k=math.nan, R=math.nan,
                   D=math.nan, r_ref=math.nan, mode="FINAL", note="")
        with open(log_path, "a", newline="") as f:
            csv.DictWriter(f, LOG_FIELDS).writerow({kk: _f(v) for kk, v in row.items()})
        if on_row:
            on_row(row)

    final = final_approach(cfg, inst, out, record if (cfg.record_final and cfg.manage_lockin) else None)
    if final is None:
        out("No contact within final_max_steps. Tip withdrawn.")
        return result
    contact = total + final
    result["contact_steps"] = contact
    out(f"CONTACT after {final} final steps; {contact} steps in total.")
    if cfg.learn_on_contact and cfg.sample:
        learn(log_path, contact, cfg, out=out)
    return result


def final_approach(cfg: Config, inst, out=print, record=None):
    """Step-and-check with the Z controller (what the Auto-Approach does):
    Z controller on -> wait until Z either locks (current at setpoint, Z inside its range) or
    runs to the extended limit -> if no contact: withdraw, take final_steps_per_cycle, repeat.
    Returns the number of coarse steps taken, or None."""
    hi, lo = inst.z_limits()            # withdraw goes to hi; the tip extends toward lo
    rng = hi - lo
    sp = abs(inst.setpoint())
    steps = 0
    out(f"Final approach: {cfg.final_steps_per_cycle} step(s) per cycle, Z range {rng * 1e9:.0f} nm, "
        f"setpoint {sp:.3g} A")
    while steps <= cfg.final_max_steps:
        if record is not None:               # Z is withdrawn here: safe to modulate and read
            inst.lockin_on(cfg.modulator, True)
            time.sleep(cfg.settle_s)
            sig = inst.read(cfg.n_avg)
            inst.lockin_on(cfg.modulator, False)
            time.sleep(0.2)
            if inst.lockin_is_on(cfg.modulator):
                raise NanonisError("modulation did not switch off; final approach stopped")
            record(steps, sig)
        inst.zctrl(True)
        t0 = time.monotonic()
        locked = False
        zprev = None
        while time.monotonic() - t0 < cfg.z_settle_s:
            time.sleep(0.15)
            z = inst.z()
            i = abs(inst.current())
            at_limit = (z - lo) < 0.03 * rng
            if at_limit:
                break
            if i > 0.5 * sp and zprev is not None and abs(z - zprev) < 0.002 * rng:
                locked = True
                break
            zprev = z
        if locked:
            out(f"  locked: Z = {(z - lo) / rng * 100:.0f}% of range above the extended limit")
            return steps
        inst.withdraw()
        inst.move(cfg.direction, cfg.final_steps_per_cycle, cfg.motor_group)
        steps += cfg.final_steps_per_cycle
        if steps % 50 < cfg.final_steps_per_cycle:
            out(f"  {steps} final steps")
    inst.withdraw()
    return None


# --------------------------------------------------------------- learn / report
def _read_log(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    n = np.array([float(r["total_steps"]) for r in rows])
    S = np.array([float(r["signal_corr"]) for r in rows])
    return n, S


def learn(log_path, contact_steps, cfg: Config, sample=None, out=print, replace=False):
    """Turn an approach log + the step count at contact into the sample reference.
    By default the new curve is merged with the previous one, so near-contact data from an
    earlier run is not lost when this run stopped further out."""
    n, S = _read_log(log_path)
    rem = contact_steps - n
    keep = rem > 0
    ref = Reference.from_points(rem[keep], S[keep], signal_name=signal_key(cfg), mod_amp=cfg.mod_amp,
                                mod_freq_Hz=cfg.mod_freq_Hz,
                                source=f"{os.path.basename(log_path)}, contact at {contact_steps:.0f}")
    p = ref_path(cfg, sample)
    if os.path.exists(p):
        if not replace:
            try:
                ref = ref.merged_with(Reference.load(p), cfg.ref_new_weight, out=out)
            except Exception as e:  # noqa: BLE001
                out(f"Could not merge with the previous reference ({e}); replacing it.")
        os.replace(p, p.replace(".json", f".prev_{time.strftime('%Y%m%d_%H%M%S')}.json"))
    ref.save(p)
    out(f"Reference saved: {p} ({ref.remaining[0]:.0f}-{ref.remaining[-1]:.0f} steps from contact). "
        f"{ref.source}")
    return ref


def report(log_path, contact_steps, out=print):
    """Show how k and R behaved vs the real remaining distance, to choose stop_ratio."""
    with open(log_path) as f:
        rows = list(csv.DictReader(f))
    def num(x, fmt):
        try:
            return format(float(x), fmt)
        except ValueError:
            return "-"
    out(f"{'remaining':>10} {'k/step':>11} {'R':>7} {'D':>9}  mode")
    for r in rows:
        if r["mode"] == "FINAL":
            continue
        rem = contact_steps - float(r["total_steps"])
        out(f"{rem:10.0f} {num(r['k'], '11.3g')} {num(r['R'], '7.2f')} {num(r['D'], '9.0f')}  {r['mode']}")
    out("Pick stop_ratio = the R you are happy to stop at (look at its 'remaining').")


def record_retract(cfg: Config, inst, steps=6000, block=50, ratio=1.0, out=print):
    """From tunnelling range: withdraw, walk AWAY in small blocks recording the signal, save the
    sample reference. ratio = approach step size / retract step size, if known."""
    cfg.validate()
    if not cfg.sample:
        raise ValueError("Give --sample")
    away = OPPOSITE[cfg.direction]
    name = inst.resolve_signal(cfg.signal_name, cfg.signal_index, magnitude=cfg.use_magnitude)
    out(f"Signal {name}; walking {steps} steps {away} in blocks of {block}")
    inst.withdraw()
    if cfg.manage_lockin:
        inst.lockin_setup(cfg.modulator, cfg.mod_amp, cfg.mod_freq_Hz)
        inst.lockin_on(cfg.modulator, True)
    time.sleep(2 * cfg.settle_s)
    ns, ss = [0], [inst.read(cfg.n_avg)]
    done = 0
    try:
        while done < steps:
            b = min(block, steps - done)
            inst.move(away, b, cfg.motor_group)
            done += b
            time.sleep(cfg.settle_s)
            ns.append(done)
            ss.append(inst.read(cfg.n_avg))
            if len(ns) % 20 == 0:
                out(f"  {done} steps away")
    except KeyboardInterrupt:
        inst.stop_motor()
        out("Interrupted: using the points so far.")
    finally:
        if cfg.manage_lockin:
            inst.lockin_on(cfg.modulator, False)
    ref = Reference.from_points(np.array(ns, float) * ratio, ss, signal_name=signal_key(cfg),
                                mod_amp=cfg.mod_amp, mod_freq_Hz=cfg.mod_freq_Hz,
                                source=f"record-retract {block}-step blocks, ratio {ratio}")
    ref.save(ref_path(cfg))
    out(f"Reference saved: {ref_path(cfg)}. Tip is now ~{done} steps back.")
    return ref


# --------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description="Capacitive coarse approach for Nanonis (derivative based)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("list-signals")
    a.add_argument("--host", default="127.0.0.1")
    a.add_argument("--port", type=int, default=6501)

    r = sub.add_parser("run")
    r.add_argument("--config", required=True)
    r.add_argument("--sample")
    r.add_argument("--finish", choices=["script", "nanonis", "none"])
    r.add_argument("--stop-ratio", dest="stop_ratio", type=float)

    lr = sub.add_parser("learn")
    lr.add_argument("log")
    lr.add_argument("--config", required=True)
    lr.add_argument("--sample", required=True)
    g = lr.add_mutually_exclusive_group(required=True)
    g.add_argument("--contact-steps", type=float, help="total steps at contact")
    g.add_argument("--final-steps", type=float, help="steps the final (auto-)approach took after the log")
    lr.add_argument("--replace", action="store_true", help="replace the old reference instead of merging")

    rp = sub.add_parser("report")
    rp.add_argument("log")
    g = rp.add_mutually_exclusive_group(required=True)
    g.add_argument("--contact-steps", type=float)
    g.add_argument("--final-steps", type=float)

    rr = sub.add_parser("record-retract")
    rr.add_argument("--config", required=True)
    rr.add_argument("--sample", required=True)
    rr.add_argument("--steps", type=int, default=6000)
    rr.add_argument("--block", type=int, default=50)
    rr.add_argument("--ratio", type=float, default=1.0)

    args = ap.parse_args(argv)

    if args.cmd == "list-signals":
        inst = Nanonis(args.host, args.port)
        try:
            for i, s in enumerate(inst.signal_names()):
                print(f"{i:3d}  {s}")
        finally:
            inst.close()
        return 0

    def contact_from(args, log):
        if args.contact_steps is not None:
            return args.contact_steps
        with open(log) as f:
            coarse = [r for r in csv.DictReader(f) if r["mode"] != "FINAL"]
        return float(coarse[-1]["total_steps"]) + args.final_steps

    if args.cmd == "report":
        report(args.log, contact_from(args, args.log))
        return 0

    if args.cmd == "learn":
        cfg = load_config(args.config, {})
        learn(args.log, contact_from(args, args.log), cfg, sample=args.sample, replace=args.replace)
        return 0

    over = {"sample": getattr(args, "sample", None), "finish": getattr(args, "finish", None),
            "stop_ratio": getattr(args, "stop_ratio", None)}
    cfg = load_config(args.config, over)
    cfg.validate()
    inst = Nanonis(cfg.host, cfg.port)
    try:
        if args.cmd == "record-retract":
            record_retract(cfg, inst, args.steps, args.block, args.ratio)
            return 0
        res = run(cfg, inst)
        return 0 if res["status"] == "stopped" else 1
    finally:
        inst.close()


if __name__ == "__main__":
    sys.exit(main())
