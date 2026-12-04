# cap_approach v2: derivative-based capacitive approach (Nanonis)

The script does what you do by eye: after every block of coarse steps it looks at how much the lock-in signal changed **per step**.

| quantity | meaning |
|---|---|
| `k` | signal change per step (sign-adjusted so approaching is positive) |
| `R = k / k_far` | how many times faster the signal changes now than in the first ~1000 steps |
| `D = k / (dk/dn)` | number of steps over which `k` grows e-fold; it shrinks quickly near contact and caps the block size |

## Signal: lock-in magnitude, independent of the phase

By default (`use_magnitude = true`) the script reads the **X and Y** channels of the demodulator named in `signal_name` together and uses `sqrt(X² + Y²)`. Which of X/Y you select, and whether the lock-in is phased, then does not matter, and references stay valid when someone changes the phase. Set `use_magnitude = false` to use the single channel as before.

References recorded on a single channel (X or Y) of the same demodulator are still used. The mismatch check catches a scale difference, and the magnitude is never smaller than one channel, so an old reference errs on the safe side (stops earlier).

## Safety checks at the start

- **Signal level:** abort if the lock-in signal is below `min_signal` (modulation not reaching the sample, or the wrong channel).
- **Dead signal:** abort if the first ~1000 steps change the signal by less than `min_far_change_sigma` × noise (wrong channel, modulation off, motor not moving).
- **Robust far-field slope:** `k_far` is the median of the block-to-block slopes, with the first block skipped, so a few glitchy readings (e.g. the lock-in still settling) cannot spoil `R` for the whole run. The noise comes from the median successive difference for the same reason.
- **Direction:** the slope sign is always measured in this run. If it is opposite to the reference's, the reference is ignored for that run.

## Two modes, chosen automatically

- **UNKNOWN sample (no reference).** Full speed while `R < slow_ratio`. After that the block shrinks as `R` grows and is never more than `0.3·D`. It stops at `R ≥ stop_ratio`, confirmed by one more point taken with `min_block` steps; if `R` is clearly past the line (`R ≥ 1.5·stop_ratio`, coming from the slow-down zone) it stops at once. This works on any sample, but stops on the high side.
- **KNOWN sample (`references/<sample>.json` exists).** `k` is looked up in the k-vs-remaining-steps curve recorded on earlier approaches with the same tip and sample. The script then knows the remaining distance, walks in fast, and stops about `stop_margin_steps` out.
  - It falls back to UNKNOWN mode if the remaining-distance estimate stops shrinking roughly as fast as the tip walks (reference doesn't fit this sample or spot).
  - **The reference is only used in the near field**, once `k` exceeds `ref_near_factor` (2) × the reference's far-field slope. Further out, the curves differ by 20–30% between runs (bumps, drift), so the derivative rules are used there.
  - **Past the closest point the reference covers**, it switches to the derivative (UNKNOWN) rules instead of stopping. So KNOWN mode never stops further out than UNKNOWN mode would, and the stops cannot creep outwards from run to run.

## Every landing teaches the next one

With `finish = "script"`:

1. The modulation goes **off**.
2. The script runs a step-and-check final approach: Z controller on, wait until Z either locks or runs to the extended limit, then withdraw and take `final_steps_per_cycle` steps.
3. In each cycle, while Z is withdrawn, it switches the modulation on briefly, reads the signal, and switches it off again.
4. On contact it knows the exact step count and updates the reference for this sample, covering everything down to contact.

**Averaging.** A new landing is averaged with the existing reference (`ref_new_weight = 0.5`, a running average) where the two overlap. If the curves differ by more than 2× overall (tip or sample changed?), the new curve is used without averaging and a warning is printed. Old points outside the new run's range are kept. The previous file is saved as `<sample>.prev_<date>.json`. Use `learn --replace` to start over.

**The modulation is never on while the Z controller is on.**

So the first approach on a new sample uses UNKNOWN mode, and the following ones use KNOWN mode. A new tip or a new area of the sample counts as a new reference: use a new `--sample` name, or delete the file.

With `finish = "nanonis"` the script starts the Nanonis Auto-Approach instead. To learn from that landing, afterwards run `learn <log> --final-steps N`.

## Commands

```
python cap_approach.py list-signals
python cap_approach.py run --config approach.toml --sample Au111_tipA
python cap_approach.py report logs/cap_log_....csv --contact-steps N   # or --final-steps N
python cap_approach.py learn  logs/cap_log_....csv --config approach.toml --sample Au111_tipA --final-steps N
python cap_approach.py record-retract --config approach.toml --sample Au111_tipA   # from tunnelling: walk away and record
```

- **Logs:** every run is logged to `logs/` (the final-approach readings too).
- **Stopping:** Ctrl-C stops the motor and switches the modulation off.

## First tests on Au(111)

1. **Check the basics:** `signal_name` (any X or Y channel of the demodulator you use), `direction` if yours is not `Z-`, and that `final_steps_per_cycle` is well below one Z range in steps. Keep a small DC bias on so the current check works.
2. **First run, one hand on Stop.** Use `--finish nanonis` (or `script` with `ask_before_finish = true`) and watch the printed `k`, `R` and `D`. Compare them with when you would stop by eye.
3. **Choose `stop_ratio`.** After a landing, `report` lists `k`, `R` and `D` against the real remaining steps. Set `stop_ratio` to the `R` you are comfortable stopping at.
4. **Repeat.** The next approaches on the same spot run in KNOWN mode. Check how close they stop and how many final steps they needed.

## Notes and limits

- **Start far.** `R` is relative to the slope at the start of the run. If you start already close, `R` stays small. The `D` cap and the accel guard still slow the approach, but start from a retracted position.
- **What the reference stores:** absolute slopes for one demodulator (magnitude) or channel, modulation amplitude/frequency, tip and sample. A different demodulator or modulation means it is ignored and the script runs in UNKNOWN mode.
- **Z polarity:** the final approach assumes "withdraw" goes to the upper Z limit and the tip extends toward the lower one, as in the Nanonis docs. Contact = current above half the setpoint, with Z stable inside its range.
- **Drift:** drift correction is off by default. The slopes are local, so slow drift barely matters.
