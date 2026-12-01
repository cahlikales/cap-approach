# cap_approach v2: derivative-based capacitive approach (Nanonis)

The script does what you do by eye: after every block of coarse steps it looks at how much the lock-in signal changed **per step**.

| quantity | meaning |
|---|---|
| `k` | signal change per step (sign-adjusted so approaching is positive) |
| `R = k / k_far` | how many times faster the signal changes now than in the first ~1000 steps |
| `D = k / (dk/dn)` | number of steps over which `k` grows e-fold; it shrinks quickly near contact and caps the block size |

## Two modes, chosen automatically

- **UNKNOWN sample (no reference).** Full speed while `R < slow_ratio`. After that the block shrinks as `R` grows and is never more than `0.3·D`. It stops at `R ≥ stop_ratio`. This works on any sample, but stops on the high side.
- **KNOWN sample (`references/<sample>.json` exists).** `k` is looked up in the k-vs-remaining-steps curve recorded on earlier approaches with the same tip and sample. The script then knows the remaining distance, walks in fast, and stops about `stop_margin_steps` out.
  - It falls back to UNKNOWN mode if the remaining-distance estimate stops shrinking roughly as fast as the tip walks (reference doesn't fit this sample or spot).
  - It also stops at the closest distance the reference covers.

## Every landing teaches the next one

With `finish = "script"`:

1. The modulation goes **off**.
2. The script runs a step-and-check final approach: Z controller on, wait until Z either locks or runs to the extended limit, then withdraw and take `final_steps_per_cycle` steps.
3. In each cycle, while Z is withdrawn, it switches the modulation on briefly, reads the signal, and switches it off again.
4. On contact it knows the exact step count and saves the reference for this sample, covering everything down to contact.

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

1. **Check the basics:** `direction`, `signal_name`, and that `final_steps_per_cycle` is well below one Z range in steps. Keep a small DC bias on so the current check works.
2. **First run, one hand on Stop.** Use `--finish nanonis` (or `script` with `ask_before_finish = true`) and watch the printed `k`, `R` and `D`. Compare them with when you would stop by eye.
3. **Choose `stop_ratio`.** After a landing, `report` lists `k`, `R` and `D` against the real remaining steps. Set `stop_ratio` to the `R` you are comfortable stopping at.
4. **Repeat.** The next approaches on the same spot run in KNOWN mode. Check how close they stop and how many final steps they needed.

## Notes and limits

- **Start far.** `R` is relative to the slope at the start of the run. If you start already close, `R` stays small. The `D` cap and the accel guard still slow the approach, but start from a retracted position.
- **What the reference stores:** absolute slopes for one lock-in channel, modulation amplitude/frequency, tip and sample. If any of these differ, it is ignored and the script runs in UNKNOWN mode.
- **Z polarity:** the final approach assumes "withdraw" goes to the upper Z limit and the tip extends toward the lower one, as in the Nanonis docs. Contact = current above half the setpoint, with Z stable inside its range.
- **Drift:** drift correction is off by default. The slopes are local, so slow drift barely matters.
