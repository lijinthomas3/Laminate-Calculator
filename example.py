"""
Example: pull a quasi-isotropic carbon/epoxy laminate and look inside it.
Run with:  python example.py
"""

import matplotlib.pyplot as plt

from laminate import CARBON_EPOXY, Laminate

# --- Change these three lines to study your own laminate ------------------
material = CARBON_EPOXY          # or Ply("my flax/epoxy", E1=..., E2=..., ...)
layup = "[0/45/-45/90]s"         # angles from the top ply; s = symmetric
load = (100, 0, 0)               # Nx, Ny, Nxy in N per mm of width
# --------------------------------------------------------------------------

laminate = Laminate(material, layup)
s = laminate.stiffness()
failure = laminate.first_failure(N=load)

print(f"{material.name}, {layup}, {laminate.h:.2f} mm thick")
print(f"Ex   = {s['Ex'] / 1000:6.1f} GPa")
print(f"Ey   = {s['Ey'] / 1000:6.1f} GPa")
print(f"Gxy  = {s['Gxy'] / 1000:6.1f} GPa")
print(f"nuxy = {s['nuxy']:6.3f}")
print(f"First ply to fail: ply {failure['ply']} ({failure['angle']:g} degrees), "
      f"at {failure['load_factor']:.2f} times this load")

# Chart of the stress in the load direction through the thickness
rows = laminate.ply_stresses(N=load)
stress = [r["xy"][0] for r in rows]
depth = [r["z"] for r in rows]

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
ax.fill_betweenx(depth, 0, stress, color="#cfe0ee", linewidth=0)
ax.plot(stress, depth, color="#0b4f8a", linewidth=2)
for z in laminate.z:
    ax.axhline(z, color="#d5d5d5", linewidth=0.6, zorder=0)
for angle, z0, z1 in zip(laminate.angles, laminate.z[:-1], laminate.z[1:]):
    ax.text(1.02, (z0 + z1) / 2, f"{angle:g}°", va="center",
            transform=ax.get_yaxis_transform())
ax.axvline(0, color="black", linewidth=0.8)
ax.set_xlim(min(min(stress) * 1.08, 0), max(max(stress) * 1.08, 0))
ax.set_ylim(laminate.h / 2, -laminate.h / 2)  # top ply at the top
ax.set_xlabel("Stress in the load direction, MPa")
ax.set_ylabel("Position through the thickness, mm")
ax.set_title(f"Ply stresses in {layup} under Nx = {load[0]:g} N/mm", loc="left", fontsize=11)
fig.savefig("stress_profile.png", dpi=200)
print("Chart saved as stress_profile.png")
