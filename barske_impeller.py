import numpy as np

#--- INPUT VARIABLES ---#

Q = 0.01 # m^3/s, Volumetric Flow Rate
PT_I = 690000 # Pa, Pump Inlet Total Pressure
N = 3141.59 # rad/s, Shaft Speed
H = 370 # m, Head Rise

R_H = 0.005 # m, Impeller Hub Radius
R_I = 0.020 # m, Inlet Radius
R_E = 0.040 # m, Exit Radius

Z = 8 # Number of Impeller Blades
T_B = 0.001 # m, Blade Thickness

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

A_flow[0] = np.pi() * (r[1]**2 - R_H**2)

cm[0] = Q/A_flow[0]
cm[1] = cm[0] * K_A

A_flow[1] = Q/cm[1]

b[1] = Q/(cm[1]*(2*np.pi()*r[1] - Z*T_B))

A_flow[4] = np.pi()*R_E**2

c[4] = Q/A_flow[4]

r[2] = np.sqrt((2*9.81*H + r[1]**2*N**2 + cm[1]**2 - c[4]**2)/(N**2*(1+K_R)))