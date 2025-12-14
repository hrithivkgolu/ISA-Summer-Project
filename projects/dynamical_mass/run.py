import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from astropy.constants import G, c
from astropy.cosmology import Planck18 as cosmo
import astropy.units as u


# Constants:

H_0 = (70 * u.km / u.s / u.Mpc).to(u.s**-1) # Hubble constant in SI
c =  c.to(u.m/u.s) # Speed of light in m/s
q0= -0.534  # Deceleration parameter (assumed from Planck fit KEEP it as it is)

df = pd.read_csv("csv project1.csv") # Download the data as instructed in the pdf

# Calculating the average specz for each id:
averaged_df = df.groupby('objid').agg({'specz': 'mean','ra': 'first','dec': 'first','proj_sep': 'first',}).reset_index()


# Plot the dsitribution of redshift as histogram and a boxplot 

fig, axs = plt.subplots(nrows=2, figsize=(8, 6), constrained_layout=True)
fig.suptitle("Distribution of redshift for this data\n", fontsize=18)

axs[0].hist(averaged_df["specz"], bins=90, color='skyblue', edgecolor='black')
axs[0].set_ylabel('Frequency')
axs[0].set_title("Distribution")

axs[1].boxplot(averaged_df["specz"], vert=False)
axs[1].set_xlabel('Redshift')
axs[1].set_title("\nBoxplot of redshift")

plt.show()


# Filtering the data based on specz values, used 3 sigma deviation from mean as upper limit.

# 3*sigma logic for cluster

mean_z = np.mean(averaged_df["specz"])
std_z = np.std(averaged_df["specz"])
lower_limit = mean_z - 3 * std_z
upper_limit = mean_z + 3 * std_z

averaged_df = averaged_df[(averaged_df["specz"] >= lower_limit) & (averaged_df["specz"] <= upper_limit)].copy()

plt.figure(figsize=(8, 5))

plt.hist(averaged_df["specz"], bins=30, color='skyblue', edgecolor='black')
plt.xlabel("Redshift")
plt.ylabel("Galaxy count")
plt.title("Redshift distribution of cluster (within 3σ)")
plt.show()


#velocity = redshift * speed of light in (m/s)
averaged_df["velocity"] = averaged_df["specz"]* c *u.m/u.s


#plot the velocity column created as hist

plt.figure(figsize=(8, 5))

plt.hist(averaged_df["velocity"], bins=30, color='skyblue', edgecolor='black')
plt.xlabel("velocity (m/s)")
plt.ylabel("Galaxy count")
plt.title("Velocity of the galaxies in the cluster")
plt.show()


cluster_redshift = averaged_df['specz'].mean()
averaged_df["velocity_dispersion"] = c.to(u.km/u.s) * (((1 + averaged_df["specz"])**2 - (1 + cluster_redshift)**2) /((1 + averaged_df["specz"])**2 + (1 + cluster_redshift)**2))


disp = averaged_df["velocity_dispersion"].std()*u.km/u.s

print(f"The value of the cluster redshift = {cluster_redshift:.4}")
print(f"The characteristic value of velocity dispersion of the cluster along the line of sight = {disp:.4}.")


averaged_df.describe()


#Plot histogram for proj sep column

plt.figure(figsize=(8, 5))
plt.hist(averaged_df['proj_sep'], bins=30, color='skyblue', edgecolor='black')
plt.xlabel('Projected Separation (arcmin)') 
plt.ylabel('Galaxy Count')
plt.title('Histogram of Projected Separation')
plt.grid(True, linestyle='--', alpha=0.6)
plt.show()

arcmin = averaged_df["proj_sep"].mean()


r=((c*cluster_redshift)/H_0) * (1- (cluster_redshift*(1+q0)/2))
ra=r/(1+cluster_redshift)
print(ra)
theta_arcmin = arcmin * u.arcmin
theta_rad = theta_arcmin.to(u.rad).value
diameter= ra*theta_rad

diameter_mpc = diameter.to(u.Mpc)

print(f"diameter of the cluster is {diameter_mpc}")

### Calculating the dynamical mass in solar masses:
radius_m = (diameter_mpc / 2).to(u.m)
disp_m = disp.to(u.m/u.s)
M_dyn = (3 * (disp_m**2) * radius_m / G).to(u.Msun)
print(f"Dynamical Mass of the cluster is {M_dyn:.2e} ")