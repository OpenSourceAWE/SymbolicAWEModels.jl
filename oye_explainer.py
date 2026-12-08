"""Illustrate the Øye separation lag on a synthetic polar, with the split of PR VSM#439."""
import numpy as np
import matplotlib.pyplot as plt

alpha = np.radians(np.linspace(-5, 35, 801))
alpha0 = np.radians(-2.0)
slope = 2 * np.pi
f_true = 1 / (1 + np.exp((np.degrees(alpha) - 15) / 2.0))
cl_static = slope * (alpha - alpha0) * ((1 + np.sqrt(f_true)) / 2) ** 2

# Split as in VortexStepMethod.jl#439 (Hansen, Gaunaa & Madsen, Risø-R-1354)
pos = alpha - alpha0 > np.radians(0.5)
steepest = np.max(cl_static[pos] / (alpha[pos] - alpha0))
cl_att = steepest * (alpha - alpha0)
ratio = np.clip(cl_static / np.where(np.abs(cl_att) > 1e-9, cl_att, 1e-9), 0, 1)
sqrt_f_kirchhoff = np.clip(2 * np.sqrt(ratio) - 1, 0, 1)
cl_sep = cl_att * (1 + 3 * sqrt_f_kirchhoff) / (4 * (1 + sqrt_f_kirchhoff))
cl_sep = np.maximum.accumulate(np.where(alpha > alpha0, cl_sep, -np.inf))
cl_sep = np.where(alpha > alpha0, cl_sep, cl_att / 4)
gap = cl_att - cl_sep
f_st = np.clip(np.where(gap > 1e-9, (cl_static - cl_sep) / np.where(gap > 1e-9, gap, 1), 1),
               0, 1)

def interp(table, a):
    return np.interp(a, alpha, table)

def pitch_loop(mean_deg, amp_deg, reduced_freq, chords=4.0, cycles=4, n=8000):
    """Integrate df/ds = (f_st - f)/chords in chords travelled s, alpha = mean + amp·sin(2k s)."""
    s = np.linspace(0, cycles * np.pi / reduced_freq, n)
    a = np.radians(mean_deg + amp_deg * np.sin(2 * reduced_freq * s))
    f = np.empty(n)
    f[0] = interp(f_st, a[0])
    for i in range(1, n):
        ds = s[i] - s[i - 1]
        f[i] = f[i - 1] + ds * (interp(f_st, a[i - 1]) - f[i - 1]) / chords
    cl = f * interp(cl_att, a) + (1 - f) * interp(cl_sep, a)
    last = s > (cycles - 1) * np.pi / reduced_freq
    return np.degrees(a[last]), cl[last]

def step_response(a_from, a_to, chords=4.0, n=4000, s_end=30):
    s = np.linspace(0, s_end, n)
    a = np.where(s < 2, np.radians(a_from), np.radians(a_to))
    f = np.empty(n)
    f[0] = interp(f_st, a[0])
    for i in range(1, n):
        f[i] = f[i - 1] + (s[i] - s[i - 1]) * (interp(f_st, a[i - 1]) - f[i - 1]) / chords
    cl = f * interp(cl_att, a) + (1 - f) * interp(cl_sep, a)
    return s, f, cl

deg = np.degrees(alpha)
fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))

ax = axes[0, 0]
ax.plot(deg, cl_att, "C0--", label="Cl_att: attached line (no separation)")
ax.plot(deg, cl_sep, "C3--", label="Cl_sep: fully separated")
ax.plot(deg, cl_static, "k", lw=2.5, label="Cl_static: measured/NeuralFoil polar")
ax.set(xlabel="α [°]", ylabel="Cl", ylim=(-0.5, 3.2),
       title="1. Split: the static polar lies between two curves")
ax.legend(loc="upper left", fontsize=9)
ax.grid(alpha=0.3)

ax = axes[0, 1]
ax.plot(deg, f_st, "C2", lw=2.5)
ax.set(xlabel="α [°]", ylabel="f_st", ylim=(-0.05, 1.05),
       title="2. f_st(α) = (Cl_static − Cl_sep)/(Cl_att − Cl_sep)\n"
             "how far up from Cl_sep towards Cl_att the polar sits")
ax.axvline(15, color="gray", lw=0.8, ls=":")
ax.text(15.5, 0.9, "stall", color="gray")
ax.grid(alpha=0.3)

ax = axes[1, 0]
s, f, cl = step_response(10, 20)
ax.plot(s, f, "C2", lw=2, label="f (lagging state)")
ax.plot(s, cl / cl.max(), "k", lw=2, label="Cl / max")
ax.axhline(interp(f_st, np.radians(20)), color="C2", ls=":", lw=1, label="f_st(20°): target")
ax.axvline(2, color="gray", lw=0.8)
ax.text(2.3, 0.05, "α steps 10° → 20°", color="gray")
ax.set(xlabel="chords travelled  (s = V·t/c)", ylabel="",
       title="3. Step past stall: lift first jumps up along Cl_att,\n"
             "then f decays to f_st over ~τ = 4 chords")
ax.legend(fontsize=9, loc="center right")
ax.grid(alpha=0.3)

ax = axes[1, 1]
ax.plot(deg, cl_static, "k", lw=2.5, label="static polar")
for k, color in [(0.02, "C1"), (0.1, "C4"), (0.3, "C0")]:
    a, cl = pitch_loop(15, 8, k)
    ax.plot(a, cl, color, lw=1.5, label=f"pitch oscillation, k = ωc/2V = {k}")
ax.set(xlim=(4, 26), ylim=(0.5, 3.2), xlabel="α [°]", ylabel="Cl",
       title="4. Pitch 15° ± 8°: slow → static polar, fast → hysteresis loop\n"
             "(loop width sets τ; loop shape tests Cl_att/Cl_sep)")
ax.legend(fontsize=9, loc="upper left")
ax.grid(alpha=0.3)

fig.suptitle("Øye separation lag on a synthetic polar   ·   "
             "Cl = f·Cl_att + (1 − f)·Cl_sep,   df/dt = (f_st(α) − f)/τ", fontsize=12)
fig.tight_layout()
fig.savefig(__file__.replace(".py", ".png"), dpi=130)
