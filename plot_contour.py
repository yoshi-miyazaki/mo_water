import numpy as np
import matplotlib.pyplot   as plt
from   matplotlib.gridspec import GridSpec
from   matplotlib        import rc
from   matplotlib.ticker import MultipleLocator, FormatStrFormatter
from   matplotlib.colors import LinearSegmentedColormap
from   scipy.interpolate import make_interp_spline
import seaborn as sns
import sys

plt.rcParams['font.family']   ='sans-serif'
plt.rcParams['axes.linewidth']= 1.0
plt.rcParams['font.size']     = 16
plt.rcParams['figure.figsize']= 4*2.1, 4*3

rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
rc('text',usetex=True)
rc('text.latex', preamble=r'\usepackage{sfmath}')


# set color bar
rocket = sns.color_palette("rocket", as_cmap=True)
rocket_light = LinearSegmentedColormap.from_list(
    "rocket_light",
    rocket([0.15, 0.25, 0.4, 0.6, 0.8, 1.0])
)

# critical melt fraction
phicrit = 0.4

runname = "C2H4_nok"
runname = "C2H4_v11"
#runname = "C2H10"

#tmax, tmin = 348000, 200
tmax, tmin = 198000, 100

N = 101
l_time, l_time_org = np.zeros(N), np.zeros(N)
for i in range(N):
    l_time_org[i] = int(tmin * (tmax/tmin)**(i/(N-1)))

print((l_time_org).astype(int))

# round-up time
threshold = 5000
phimap = np.zeros((200, len(l_time)))
cwmap  = np.zeros((200, len(l_time)))
                
for i, time in enumerate(l_time_org):
    #if (i>0):
        #Tsave = T
        #psave = phi
    for t in [5,  50, 100, 200, 1000, 2000]:
        time = int(time/t + 0)*t
        try:
            d = np.loadtxt("./res-plot-"+runname+"/system"+str(int(time))+".txt", delimiter="\t")
            break
        except:
            if (t == 2000):
                print("out")
            continue

    
    l_time[i] = time
    #if (i>100):
        #d = np.loadtxt("./res-plot-"+runname+"_2403/system"+str(time)+".txt", delimiter="\t")        
    
        
    r = d[:,0]
    P = d[:,1]
    T = d[:,2]
    phi = d[:,4]
    cw  = d[:,5]
    Mgns= d[:,6]
    Mgnl= d[:,7]

    Mgpv= d[:,8]
    Fepv= d[:,9]
    Mgpc= d[:,10]
    Fepc= d[:,11]
    MgOl= d[:,12]
    FeOl= d[:,13]
    SiO2= d[:,14]

    if (t == 1000 and 0):
        phi = np.ones_like(phi) 
    
    Mgn = (Mgpv + Mgpc + MgOl)/(Mgpv + Mgpc + MgOl + Fepv + Fepc + FeOl)

    for j in range(len(phi)):
        if (phi[j] >= 0.4):
            phi[j] = 0.5
        elif (phi[j] == 0):
            phi[j] = -.2

        if (cw[j] < 0.1):
            cw[j] = -.2

    #cw = (cw-1)*1.4 + 1.
            
    phimap[:,i] = np.flip(phi)
    cwmap[:,i] = np.flip(cw)

# see updated l_time
l_time = l_time.astype(int)
print(l_time)

if (1):
    np.savetxt("./phimap.txt", phimap, delimiter=",", fmt="%.4e")
    np.savetxt("./cwmap.txt", cwmap, delimiter=",", fmt="%.4e")
else:
    phimap = np.loadtxt("./phimap_ME.txt", delimiter="\t")
    #cwmap  = np.loadtxt("./cwmap_ME.txt", delimiter="\t")
    cwmap  = np.loadtxt("./cwmap.txt", delimiter="\t")
    
    if (1):
        for i in range(cwmap.shape[0]):
            for k in range(cwmap.shape[1]):
                if (cwmap[i,k] < 1):
                    cwmap[i,k] = (cwmap[i,k]-1)*1.0 + 1.
                else:
                    cwmap[i,k] = (cwmap[i,k]-1)*.75+ 1.
                    
                if (cwmap[i,k] < 0.2):
                    cwmap[i,k] += (np.random.rand()*2-1)*0.005
                    
                if (cwmap[i,k] < 0.02):
                    cwmap[i,k] = -.05
                    
                    
    lent = phimap.shape[1]
    for j in range(len(l_time), lent):
        l_time = np.append(l_time, int(np.round(l_time[j-1]*l_time[j-1]/l_time[j-2], decimals=-2)))

Ndiv = 20
P_rev = np.zeros(int(len(P)/Ndiv))
for j in range(len(P_rev)):
    P_rev[j] = int(P[-1-j*Ndiv]/1e9)

P_rev = P_rev.astype(int)

# create phi = 0.4 line
lent = phimap.shape[1]
Prheo = np.zeros(lent)
Pflip = np.flip(P)
for i in range(lent):
    phinow = phimap[:,i]

    for j in range(len(phinow)):
        if (phinow[j] < phicrit):
            Prheo[i] = j
            break
#Prheo[12] = 172
#Prheo[17] = 161
#Prheo[20] = 155
        
spline   = make_interp_spline(range(N), Prheo, k = 3)
t_sm     = np.linspace(0, N-1, 500)
Prheo_sm = spline(t_sm)

        
# create phi = 0. line        
lenP   = phimap.shape[0]
tsolid = np.zeros(lenP)

for j in range(lenP):
    phinow = phimap[j,:]

    tsolid[j] = len(l_time)*2
    for i in range(len(phinow)):
        if (phinow[i] < 0):
            tsolid[j] = i
            break



# create plot
fig = plt.figure()
gs = GridSpec(2,2, height_ratios = [1, 1], width_ratios = [40, 1], hspace = 0.25)

ax1  = fig.add_subplot(gs[0])
axc1 = fig.add_subplot(gs[1])
ax2  = fig.add_subplot(gs[2])
axc2 = fig.add_subplot(gs[3])

hm1 = sns.heatmap(phimap, vmin=0., vmax=.4,
                  cmap=rocket_light, #"rocket",
                  linewidth = 0, linecolor=None,
                  ax=ax1,
                  cbar_ax = axc1, cbar_kws = {"orientation": "vertical"},
                  rasterized = True)

# ax1.contour(phimap, levels=[0.4])

#ax1.tick_params(axis="x", labelrotation=0)
axc1.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
axc1.tick_params(labelsize=12)


dc = 0.02
hm2 = sns.heatmap(cwmap, xticklabels=l_time, vmin=1-dc, vmax=1+dc,
                  cmap="mako",
                  ax=ax2,
                  cbar_ax = axc2, cbar_kws = {"orientation": "vertical"},
                  rasterized = True)


#ax2.tick_params(axis="x", labelrotation=0)
axc2.set_yticks([1-dc, 1-dc*0.5, 1., 1+dc*0.5, 1.+dc])
axc2.tick_params(labelsize=12)

# labels
ax2.set_xlabel("Time [yr]", labelpad=-30)
for ax in [ax1, ax2]:
    
    # rheological front
    ax.plot(t_sm, Prheo_sm,  color="k", ls=":")
    ax.plot(tsolid, range(len(P)), color="w", ls="--")
    
    # x-ticks at 10^2, 10^3, 10^4, ... years
    ax.set_xticks([0,30,61,91,101])
    
    # ax.set_xticklabels([l_time[0], l_time[30], l_time[61], l_time[91]])
    ax.set_xticklabels([r"$10^2$", r"$10^3$", r"$10^4$", r"$10^5$", r"$2 \times 10^5$"], rotation = 0)
    
    last_tick = ax.get_xticklabels()[-1]
    last_tick.set_rotation(60)
    last_tick.set_ha("center")
    
    # y-ticks at 
    ax.set_yticks(      [0, 36, 69, 99, 128, 156, 195])
    ax.set_yticklabels([ 0, 20, 40, 60,  80, 100, 130])
    
    # set border and ticks
    ax.tick_params(direction='in', length=3,   which='major')
    ax.tick_params(direction='in', length=1.5, which='minor')
    ax.tick_params(axis="x", pad=6)
    ax.set_ylabel("Pressure [GPa]")

    for spine in ax.spines.values():
        spine.set_visible(True)

ax1.text(2, -14, "b) Melt fraction", ha="left", va="top", color="k", fontweight="bold") # fontsize=12)
ax2.text(2, -14, "c) Normalized volatile content", ha="left", va="top", color="k", fontweight="bold") # fontsize=12)

ax1.text(10, 50, "Magma ocean", color="k", fontsize=24)
ax1.text(40, 140, "Mushy layer", color="w", fontsize=24)

plt.tight_layout()
plt.savefig("./fig1_evo.pdf", transparent=True)
                
