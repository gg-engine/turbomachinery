import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon

#--- INPUT VARIABLES ---#

Q = 0.0013518 # m^3/s, Volumetric Flow Rate
PT_I = 690000 # Pa, Pump Inlet Total Pressure
N = 3141.59 # rad/s, Shaft Speed
H = 852.667981096 # m, Head Rise

R_H = 0.010 # m, Impeller Hub Radius
R_I = 0.018 # m, Inlet Radius
R_E = 0.010 # m, Exit Radius

Z = 8 # Number of Impeller Blades
T_B = 0.003 # m, Blade Thickness

K_A = 1.1 # Inlet acceleration factor
K_R = 0.7 # Diffuser Pressure Recovery Factor

# Station 0: Pump Inlet
# Station 1: Blade Inlet
# Station 2: Blade Exit
# Station 3: Diffuser Throat 
# Station 4: Diffuser Exit

STATION_QTY = 5

A_flow = np.zeros(STATION_QTY) # m^2, Flow Area
cm = np.zeros(STATION_QTY) # m/s, Meridional Velocity
c = np.zeros(STATION_QTY) # m/s, Fluid Velocity
p_stat = np.zeros(STATION_QTY) # Pa, Static Pressure
p_tot = np.zeros(STATION_QTY) # Pa, Total Pressure
b = np.zeros(STATION_QTY) # m, Blade Height
r = np.zeros(STATION_QTY) # m, Radius 

# --------------- PARAMETER POPULATION --------------- #

r[0] = R_I
r[1] = R_I

A_flow[0] = np.pi * (r[1]**2 - R_H**2)

cm[0] = Q/A_flow[0]
cm[1] = cm[0] * K_A

A_flow[1] = Q/cm[1]

b[1] = Q/(cm[1]*(2*np.pi*r[1] - Z*T_B))

A_flow[4] = np.pi*R_E**2

c[4] = Q/A_flow[4]

r[2] = np.sqrt((2*9.81*H + r[1]**2*N**2 + cm[1]**2 - c[4]**2)/(N**2*(1+K_R)))




def plot_barske_impeller(hub_radius, blade_inner_radius, blade_outer_radius,
                         num_blades, blade_thickness, disk_radius=None):

    if disk_radius is None:
        disk_radius = blade_outer_radius

    if not 0 < hub_radius <= blade_inner_radius < blade_outer_radius:
        raise ValueError("Need 0 < hub_radius <= blade_inner_radius < blade_outer_radius")
    if disk_radius < hub_radius:
        raise ValueError("disk_radius cannot be smaller than hub_radius")
    if not isinstance(num_blades, (int, np.integer)) or num_blades < 1:
        raise ValueError("num_blades must be a positive integer")
    if not 0 < blade_thickness < 2 * blade_inner_radius:
        raise ValueError("Need 0 < blade_thickness < 2 * blade_inner_radius")

    half_in = np.arcsin(blade_thickness / (2 * blade_inner_radius))
    half_out = np.arcsin(blade_thickness / (2 * blade_outer_radius))
    if num_blades * 2 * half_in >= 2 * np.pi:
        raise ValueError("Blades overlap at the root: reduce count or thickness")

    a_out = np.linspace(-half_out, half_out, 30)
    a_in = np.linspace(half_in, -half_in, 30)
    blade = np.vstack([
        np.column_stack([blade_outer_radius * np.cos(a_out),
                         blade_outer_radius * np.sin(a_out)]),
        np.column_stack([blade_inner_radius * np.cos(a_in),
                         blade_inner_radius * np.sin(a_in)]),
    ])

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.add_patch(Circle((0, 0), disk_radius, fc="lightgray", ec="black", label="Disk"))

    for i in range(num_blades):
        theta = 2 * np.pi * i / num_blades
        c, s = np.cos(theta), np.sin(theta)
        rotation = np.array([[c, -s], [s, c]])
        ax.add_patch(Polygon(blade @ rotation.T, closed=True, fc="forestgreen",
                             ec="black", label="Blades" if i == 0 else None))

    ax.add_patch(Circle((0, 0), hub_radius, fc="dimgray", ec="black", label="Hub"))
    ax.plot(0, 0, "k+", ms=10)

    lim = 1.15 * max(disk_radius, blade_outer_radius)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.grid(True, alpha=0.3)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig, ax


plot_barske_impeller(hub_radius=R_H, blade_inner_radius=r[1],
                        blade_outer_radius=r[2], num_blades=Z,
                        blade_thickness=T_B)
plt.show()