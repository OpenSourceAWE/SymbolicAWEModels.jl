"""The static polar crossing the family of fixed-f curves of the Øye split."""
import runpy
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

split = runpy.run_path(__file__.replace("oye_fan.py", "oye_explainer.py"))
deg = np.degrees(split["alpha"])
cl_att, cl_sep, cl_static, f_st = (split[k] for k in ("cl_att", "cl_sep", "cl_static", "f_st"))
cmap = plt.get_cmap("viridis")

fig, ax = plt.subplots(figsize=(8.5, 6))
for f in [1.0, 0.8, 0.6, 0.4, 0.2, 0.0]:
    ax.plot(deg, f * cl_att + (1 - f) * cl_sep, color=cmap(f), lw=1.3, label=f"held f = {f}")
ax.plot(deg, cl_static, "k", lw=3, label="static polar (f = f_st(α))")
for a in [11, 14, 17, 20]:
    i = np.argmin(abs(deg - a))
    ax.plot(deg[i], cl_static[i], "o", color=cmap(f_st[i]), mec="k", ms=9, zorder=5)
    ax.annotate(f"f_st = {f_st[i]:.2f}", (deg[i], cl_static[i]), xytext=(6, 8),
                textcoords="offset points", fontsize=9)
ax.set(xlim=(-5, 35), ylim=(-0.5, 2.6), xlabel="α [°]", ylabel="Cl",
       title="Every fixed-f curve rises; the falling part of the static polar\n"
             "is where it crosses them while f drops with α")
ax.legend(fontsize=9, loc="upper left")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(__file__.replace(".py", ".png"), dpi=130)
