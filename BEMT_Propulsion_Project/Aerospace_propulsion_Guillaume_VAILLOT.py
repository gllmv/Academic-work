"""
Created on Mar 15 2025
----------------------------------------------------------------------------------------------
This code was written for the 2024-2025 BEMT project for the course of AERO0014 (Aerospace
Propulsion) at the University of Liege. It is exploiting the clarkypolarsRe.py and clarkypolars.m 
data file created by Thomas Lambert and Maxime Borbous ((c) Copyright 2024 University of Liege).
----------------------------------------------------------------------------------------------
Notes to run properly:
-May need to download mat4py module to run the clarkypolarRe.py file
-Requires the files of the studied airfoils and function read_txt linked to the folder to run properly
-The proper graph will be displayed using the latex extension of matplotlib, be sure to have it installed
-If you don't want to do the above, delete the lines from 28 to 38 of Aerospace_propulsion_Guillaume_VAILLOT.py to run properly

@author: Guillaume VAILLOT
Master of Aerospace engineering - ULiège
(TIME student Centrale Lille)
"""
import clarkypolarsRe as clarky
import read_txt as txt

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Arc



" !!! Important, delete the following graph settings if you're having trouble with it !!!"

plt.rcParams.update({
    "text.usetex": True,              # Use LaTeX for all text rendering
    "font.family": "serif",           # Use LaTeX's default font family
    "font.serif": ["Times"],# Use Computer Modern for a LaTeX-like font
    "font.size": 22,                  # Global font size to match LaTeX
    "axes.titlesize": 22,             # Font size for title
    "axes.labelsize": 22,             # Font size for axis labels
    "xtick.labelsize": 20,            # Font size for x-axis ticks
    "ytick.labelsize": 20,            # Font size for y-axis ticks
    "legend.fontsize": 20             # Font size for legend
})

print("-------------------Part 1-------------------")

#### Global variable
rho = 1.225         #density of air(kg/m3)
mu = 1.8e-5         #viscosity of air
v_inf = 20       #advance velocity (in m.s-1) v_inf is a global variavble in our code, its value change during the code
tol_va = 0.01       #tolerance on va2
tol_vu = 0.01       #tolerance o vu2+
n_rot= 9000/60     # propeller rotationnal speed(RPS)

omega = 0.2 #relaxation factor

#dimentions of the propelers
airfoil_n = 2
dim = [[9,4.5],[9,6],[11,7],[11,10]]#[[(1.9)/0.0254,1]] 
R = [x*1/2*0.0254 for x in [row[0] for row in dim]] # radius of the airfoils in inch

theta = [x for x in [row[0] for row in dim]]

#chord and pitch list for every airfoils
r = []
chord = []
pitch = []
col_p= 0 #collective pitch of the propeller
for i in range(len(dim)):
    file_path = f'geom/apce_{dim[i][0]}x{dim[i][1]}_geom.txt'
    data = txt.read_txt(file_path)  #[[0.25,0.5,0.75],[0.1/R[i],0.05/R[i],0.03/R[i]],[30+col_p,12+col_p,4+col_p]]                        #call function read_txt defined in read_txt file
    r.append([x*R[i] for x in data[0]])
    chord.append([x*R[i] for x in data[1]])
    pitch.append([(x)*np.pi/180 for x in data[2]])



J9 = v_inf/(n_rot*2*R[0])
J11 = v_inf/(n_rot*2*R[2])
#### 1

#BEMT Method

def iterativeBEMT(va3_0,vu2p_0, propel_num,unit_l):
    
    va3 = []
    vu2p = []
    dT = []
    dC = []
    dL = []
    dD = []
    ri_list = []
    dm = []
    wa2 = []
    wu2 = []
    va2 = []
    vu2 = []
    aoa = []
    beta = []
    Re = []
    n_list = []
    va3_test, vu2p_test = [],[]
        
    for i in range(0,len(r[propel_num])):
        n = 0
        va3_n , vu2p_n = va3_0,vu2p_0
        if unit_l==True:
            dr = 1
        else:
            dr = 0.05*R[propel_num]
        ri = r[propel_num][i]
        ci = (chord[propel_num][i])
        eps_va = tol_va + 1
        eps_vu = tol_vu + 1

        
        while (eps_va >tol_va or eps_vu> tol_vu) and n < 50:
            va2_n = (v_inf+va3_n)/2
            wa2_n = va2_n
            vu2_n = vu2p_n/2
            wu2_n = vu2_n - ri*n_rot*2*np.pi
            dm_n= 2*np.pi*ri*dr*rho*va2_n   #itterations on the velocities (supposing axial propagation)
            
            w2_n = (wa2_n**2 +wu2_n**2)**(1/2)
            beta2_n = np.atan2(wu2_n,wa2_n)
            #print(beta2_n)
            aoa_n = ((pitch[propel_num][i] +col_p*np.pi/180)- (np.pi/2 + beta2_n)) #angle of attack (with the relative speed)
            #print(aoa_n)
            Re_n = np.array(rho*w2_n/mu*ci)
            
            dL_n = clarky.clarkypolarsRe(aoa_n, Re_n)[0]*ci*1/2*rho*w2_n**2*dr   # Computation of the forces using Clark Y polars(Re,aoa)
            dD_n = clarky.clarkypolarsRe(aoa_n, Re_n)[1]*ci*1/2*rho*w2_n**2*dr    
            
            dT_n = -airfoil_n*(dL_n*np.sin(beta2_n) + dD_n*np.cos(beta2_n))
            dC_n = ri* airfoil_n*(dL_n*np.cos(beta2_n) - dD_n*np.sin(beta2_n))
            
            va3_n1 = (v_inf + dT_n/dm_n)*(1-omega) + omega*va3_n # we add relaxation on the two speed increment in order to balance potetial divergence in the method
            vu2p_n1 = (dC_n/(ri*dm_n))*(1-omega)+omega*vu2p_n
            
            eps_va = abs(va3_n1-va3_n)
            eps_vu = abs(vu2p_n1-vu2p_n)
            
            # correction
               
            va3_n,vu2p_n = va3_n1 , vu2p_n1
            n += 1
        dm.append(dm_n)
        ri_list.append(float(ri))    
        va3.append(float(va3_n))
        vu2p.append(float(vu2p_n))
        dT.append(float(dT_n))
        dC.append(float(dC_n))
        dL.append(float(dL_n))
        dD.append(float(dD_n))
        wa2.append(float(wa2_n))
        wu2.append(float(wu2_n))
        va2.append(float(va2_n))
        vu2.append(float(vu2_n))
        aoa.append(float(aoa_n))
        beta.append(float(beta2_n))
        Re.append(float(Re_n))
        n_list.append(n)
        
    return [va3, vu2p, dT, dC, n_list, ri_list, dm, va3_test, vu2p_test, va2, vu2, wa2, wu2, aoa, dL, dD, beta, Re]

"The function return multiple array linked to the iteration process, note that the n_list gives the number of iteration used for the convergence, which is helpfull to deterrmine the convergence of our algorithm"



def forces(dT,dC):      #args : discrete T and C along span, return: global T and C
    T=0
    C=0
    for i in range(0,len(dT)-1):    #integration procedure
        T+= (dT[i+1]+dT[i])/2  #here the intergration scheme is simply adding the dT of each discrete airflow calculated using iterativeBEMT() 
        C+= (dC[i+1]+dC[i])/2   
    return T,C

def absorbedpower(C):
    P = C* n_rot*2*np.pi
    return P

def prop_eff(C,T):
    nu= T*v_inf/absorbedpower(C)  # Propeller efficiency = Propulsive power/Absorbed power
    return nu #





def velocity_triangle(va,vu,wa,wu,aoa,beta): #algorithm used to plot velocity triangles for a given location on the span for a given airfoil
    
    fig = plt.figure(figsize=(10,10))
    ax = fig.add_axes([0, 0, 1, 1])  # Create an Axes manually (left, bottom, width, height in 0-1 range)
    
    a = abs(va+5)+ 15
    b = +15 + abs(-wu+vu+2) #scaling coefficient for the angles
    c= b/a
    
    ax.grid(True, zorder=0)
    x_start, y_start = -np.cos(-np.pi/2+pitch[l][k])*20, -np.sin(-np.pi/2+pitch[l][k])*20
    x_end, y_end = np.cos(-np.pi/2+pitch[l][k])*20, np.sin(-np.pi/2+pitch[l][k])*20 # 20 for scaling purpose in the schemes
    ax.plot([x_start, x_end], [y_start, y_end], color='black',label='Airfoil(*400)',linestyle=':')
    arc = Arc((0, 0), width=10, height= 10*c, angle=0, theta1=-90, theta2=-90+pitch[l][k]*180/np.pi,linewidth=3)
    ax.add_patch(arc)
    
    
    x_start_w , y_start_w = -wa, -wu
    x_start_v , y_start_v = -va, -wu
    x_start_u , y_start_u = 0,0
    
    
    ax.quiver(x_start_w , y_start_w,wa,wu,angles='xy', scale_units='xy', scale=1, color='blue',label='W')
    ax.quiver(x_start_v , y_start_v,va,vu,angles='xy', scale_units='xy', scale=1, color='green',label='V')
    plt.quiver(x_start_u , y_start_u,0,-wu+vu,angles='xy', scale_units='xy', scale=1, color='red',label='U')
    
    
    ax.quiver(0 , 0,6,0,angles='xy', scale_units='xy', scale=1, color='black')
    label = '\overrightarrow{e_a}'           # Your LaTeX expression, possibly with error
    label = label.replace('\x0b', '')
    ax.text(6, 0, f"${label}$", fontsize=22, ha='left', va='bottom')

    ax.quiver(0 , 0,0,(-wu+vu)*0.15,angles='xy', scale_units='xy', scale=1, color='black')
    label = '\overrightarrow{e_u}'           # Your LaTeX expression, possibly with error
    label = label.replace('\x0b', '')
    ax.text(0, (-wu+vu)*0.15, f"${label}$", fontsize=22, ha='left', va='bottom')

    

    label = f'\chi={(pitch[l][k]*180/np.pi):.3g}'           # Your LaTeX expression, possibly with error
    label = label.replace('\x0b', '')
    ax.text(6, -6, f"${label}$ °", fontsize=22, ha='left', va='top')
    #plt.quiver(0 , 0,10*np.cos(-np.pi+beta-aoa),10*np.sin(-np.pi+beta-aoa),angles='xy', scale_units='xy', scale=1, color='pink',label=r'$dL+dD$')
    #plt.quiver(0 , 0,5*np.cos(-np.pi/2+beta-aoa), 5*np.sin(-np.pi/2+beta-aoa) ,angles='xy', scale_units='xy', scale=1, color='pink')
    
    

    ax.plot([x_start_v , 0], [y_start_v, y_start_v], color='grey',linestyle=':')
    arc = Arc((x_start_v , y_start_v), width=10, height= 10*c, angle=0, theta1=beta*180/np.pi, theta2=0,linewidth=3)
    ax.add_patch(arc)
    label2 = rf'\beta={(beta*180/np.pi):.3g}'           
    label = label.replace('\x0b', '')
    ax.text(x_start_v+3 , y_start_v, rf"${label2}^\circ$", fontsize=22, ha='left', va='top')   
    

    theta1 = (np.pi/2+pitch[l][k]-aoa)*180/np.pi
    theta2 = (np.pi/2+pitch[l][k])*180/np.pi
    if theta2 < theta1:
        theta1, theta2 = theta2, theta1


    arc = Arc((0 , 0), width=10, height= 10*c, angle=0, theta1=theta1, theta2=theta2,linewidth=3)
    ax.add_patch(arc)
    label2 = rf'aoa={(aoa*180/np.pi):.3g}'           
    label = label.replace('\x0b', '')
    ax.text(-3 , 3, rf"${label2}^\circ$", fontsize=22, ha='right', va='bottom')
    
    ax.set_xlim(-abs(va+5), 15)  # Adjust x-axis limits
    ax.set_ylim(-15, abs(-wu+vu+2))
    ax.axhline(0, color='black',linewidth=0.5)
    ax.axvline(0, color='black',linewidth=0.5)
    
    custom_lines = [
        Line2D([0], [0], color='blue', lw=2, marker=r'$\rightarrow$', label='w $[m.s^{-1}]$'),
        Line2D([0], [0], color='green', lw=2, marker=r'$\rightarrow$', label='v $[m.s^{-1}]$'),
        Line2D([0], [0], color='red', lw=2, marker=r'$\rightarrow$', label='u $[m.s^{-1}]$'),
        #Line2D([0], [0], color='pink', lw=2, marker=r'$\rightarrow$', label='dL + dD'),
        Line2D([0], [0], color='black',linestyle=':', lw=2, label='Airfoil chord line')
    ]
    ax.legend(handles=custom_lines,loc='lower left', bbox_to_anchor=(0, 0))
      
    plt.savefig(f"graphs\Velocity{k}propeller{l}.pdf", format='pdf',bbox_inches='tight')
    plt.show()
    return
    

#Applying BEMT on the 4 propellers at 20m/s and 9000RPM

BEMT = []
T = []
C = []
Pm = []
nu_p = []
BEMTul = []
n_list_conv = []


print("---------------General data propeller at v=20m/s and n=9000RPM------------------")

for i in range(len(dim)):
    BEMT.append(iterativeBEMT(20, 0, i,False))
    T.append(forces(BEMT[i][2],BEMT[i][3])[0]),C.append(forces(BEMT[i][2],BEMT[i][3])[1])
    Pm.append(absorbedpower(C[i]))
    nu_p.append(prop_eff(C[i],T[i]))
    n_list_conv.append(BEMT[i][4])
    
    
    BEMTul.append(iterativeBEMT(20, 0, i,True)) #used to iterate the process per unit span (dr=1 in the itérative process)
    
    print(f"Airfoil {i+1}: T ={T[i]} N; Pm= {Pm[i]} W; nu_p = { nu_p[i]}")                       



"Plots for the value of thrust / power repartitions"


plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(dim)):
    plt.plot(np.array(BEMTul[j][5])/R[j], BEMTul[j][2],label=f'Propeller APC Thin Electric {dim[j][0]}x{dim[j][1]}',marker='')
plt.xlabel(r'\rmfamily Normalized radius $\frac{r}{R}$ [-]')
plt.ylabel(r'\rmfamily Thrust per unit length $\frac{dT}{dr}$ $[T.m^{-1}]$')
plt.legend(fontsize=14)
plt.savefig("graphs\dTdrrepartition.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(dim)):
    dPm=[]
    for i in range(len(BEMTul[j][3])):
        dPm.append(absorbedpower(BEMTul[j][3][i]))
    plt.plot(np.array(BEMTul[j][5])/R[j], dPm,label=f'Propeller APC Thin Electric {dim[j][0]}x{dim[j][1]}',marker='')
plt.xlabel(r'\rmfamily Normalized radius $\frac{r}{R}$ [-]')
plt.ylabel(r'\rmfamily Power per unit length $\frac{dP_m}{dr}$ $[W.m^{-1}]$')
plt.legend(fontsize=14)
plt.savefig("graphs\dPmrepartition.pdf", format='pdf',bbox_inches='tight')


plt.show()


"Speed triangle plot (variable are computed outside to utilize the BEMT variable that stores our Data)"



l=3  # number of the propeller used (from 0 - 3 in the table order off the assignment)  
k=12 # position on the propeller width (here 0.75)
wa = BEMT[l][11][k]
wu = BEMT[l][12][k]
va = BEMT[l][9][k]
vu = BEMT[l][10][k]
beta = BEMT[l][16][k]
aoa = BEMT[l][13][k]

velocity_triangle(va,vu,wa,wu,aoa,beta)



l=1  # number of the propeller used (from 0 - 3 in the table order off the assignment)  
k=12 # position on the propeller width (here 0.75)
wa = BEMT[l][11][k]
wu = BEMT[l][12][k]
va = BEMT[l][9][k]
vu = BEMT[l][10][k]
beta = BEMT[l][16][k]
aoa = BEMT[l][13][k]

velocity_triangle(va,vu,wa,wu,aoa,beta)


k = 2
wa = BEMT[l][11][k]
wu = BEMT[l][12][k]
va = BEMT[l][9][k]
vu = BEMT[l][10][k]
beta =BEMT[l][16][k]
aoa = BEMT[l][13][k]

velocity_triangle(va,vu,wa,wu,aoa,beta)

l=0  # number of the propeller used (from 0 - 3 in the table order off the assignment)  
k=12 # position on the propeller width (here 0.75)
wa = BEMT[l][11][k]
wu = BEMT[l][12][k]
va = BEMT[l][9][k]
vu = BEMT[l][10][k]
beta = BEMT[l][16][k]
aoa = BEMT[l][13][k]

velocity_triangle(va,vu,wa,wu,aoa,beta)


print("------------------Part 2------------------")
#The goal here is to change the speed in the BEMT method to obtain plots for differents advance ratios (easier than changing n)

#Preparation of the storage variable
J2 = [[],[],[],[]]
nu2 = [[],[],[],[]]
Ct = [[],[],[],[]]
Cp = [[],[],[],[]]

#Importation of the experimental data
RPM = [[4002, 5008, 6018, 6917],[4003, 5000, 6015, 6715],[3003, 3998 , 4997 , 6003],[ 3006 , 4010 , 4998 , 5501]]
for i in range(len(RPM)):
    plt.figure(figsize=(10,6),dpi=300)
    n=0
    for j in RPM[i]:
        file_path = f'rpm/apce_{dim[i][0]}x{dim[i][1]}/apce_{dim[i][0]}x{dim[i][1]}_{j}.txt'
        data = txt.read_txt(file_path)
        J2[i].append([x for x in data[0]])
        Ct[i].append([x for x in data[1]])
        Cp[i].append([x for x in data[2]])
        nu2[i].append([x for x in data[3]])
        


"Definition of the function used for the computation of J, Ct and Cp"
def advance_ratio(v,n,prop_num):
    J = v/(n*R[prop_num]*2)
    return J
def thrust_coefficient(T,n,prop_num):
    Ct = T/((R[prop_num]*2)**4*rho*n**2)
    return Ct
def power_coefficient(C,n,prop_num):
    Cp = 2*np.pi*C/((2*R[prop_num])**5*rho*n**2)
    return Cp


l=0 # 9x4.5


#the list of speed might have to change depending on the propeller used to be in the proper range
vinflist=[[3,4,5,6,6.5,7,8,9,9.5,10],[3,4,5,6,6.5,7,8,9,10,11,12,12.5],[3,4,5,6,6.5,7,8,9,10,12.5,13,14,15],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17]]#,20,22.5,25,27.5]
BEMT_list =[[],[],[],[]]
T = [[],[],[],[]]
C = [[],[],[],[]]
J = [[],[],[],[]]
nu = [[],[],[],[]]
CT = [[],[],[],[]]
CP = [[],[],[],[]]
T = [[],[],[],[]]
for k in range(len(RPM[l])):
    n_rot= RPM[l][k]/60
    for i in range(len(vinflist[k])):
        v_inf=vinflist[k][i]
        BEMT_list[k].append(iterativeBEMT(v_inf, 0, l,False))
        T[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[0])
        C[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[1])
        J[k].append(advance_ratio(v_inf, n_rot, l))
        nu[k].append(prop_eff(C[k][i], T[k][i]))
        CT[k].append(thrust_coefficient(T[k][i], n_rot, l))
        CP[k].append(power_coefficient(C[k][i], n_rot, l))


plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], nu[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],nu2[l][j],linestyle='--',color = color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Propeller efficiency $\eta$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\efficiency_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CT[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Ct[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Thrust coefficient $C_T$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Ct_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CP[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Cp[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Power coefficient $C_P$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Cp_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')
 

plt.show()


l=1 # 9x6


#the list of speed might have to change depending on the propeller used to be in the proper range
vinflist=[[3,4,5,6,6.5,7,8,9,10,11,12],[3,4,5,6,6.5,7,8,9,10,12.5,13,14],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,18],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,18,19,19.5]]#,20,22.5,25,27.5]
BEMT_list =[[],[],[],[]]
T = [[],[],[],[]]
C = [[],[],[],[]]
J = [[],[],[],[]]
nu = [[],[],[],[]]
CT = [[],[],[],[]]
CP = [[],[],[],[]]
T = [[],[],[],[]]
for k in range(len(RPM[l])):
    n_rot= RPM[l][k]/60
    for i in range(len(vinflist[k])):
        v_inf=vinflist[k][i]
        BEMT_list[k].append(iterativeBEMT(v_inf, 0, l,False))
        T[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[0])
        C[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[1])
        J[k].append(advance_ratio(v_inf, n_rot, l))
        nu[k].append(prop_eff(C[k][i], T[k][i]))
        CT[k].append(thrust_coefficient(T[k][i], n_rot, l))
        CP[k].append(power_coefficient(C[k][i], n_rot, l))


plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], nu[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],nu2[l][j],linestyle='--',color = color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Propeller efficiency $\eta$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\efficiency_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CT[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Ct[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Thrust coefficient $C_T$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Ct_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CP[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Cp[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Power coefficient $C_P$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Cp_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')
 

plt.show()


l=2 # 11x7


#the list of speed might have to change depending on the propeller used to be in the proper range
vinflist=[[3,4,5,6,6.5,7,8,9,10,11],[3,4,5,6,6.5,7,8,9,10,12.5,13,14,15],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,18,18.5,19],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,19,20,21]]#,20,22.5,25,27.5]
BEMT_list =[[],[],[],[]]
T = [[],[],[],[]]
C = [[],[],[],[]]
J = [[],[],[],[]]
nu = [[],[],[],[]]
CT = [[],[],[],[]]
CP = [[],[],[],[]]
T = [[],[],[],[]]
for k in range(len(RPM[l])):
    n_rot= RPM[l][k]/60
    for i in range(len(vinflist[k])):
        v_inf=vinflist[k][i]
        BEMT_list[k].append(iterativeBEMT(v_inf, 0, l,False))
        T[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[0])
        C[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[1])
        J[k].append(advance_ratio(v_inf, n_rot, l))
        nu[k].append(prop_eff(C[k][i], T[k][i]))
        CT[k].append(thrust_coefficient(T[k][i], n_rot, l))
        CP[k].append(power_coefficient(C[k][i], n_rot, l))


plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], nu[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],nu2[l][j],linestyle='--',color = color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Propeller efficiency $\eta$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\efficiency_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CT[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Ct[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Thrust coefficient $C_T$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Ct_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CP[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Cp[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Power coefficient $C_P$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Cp_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')
 

plt.show()

l=3 # 11x10


#the list of speed might have to change depending on the propeller used to be in the proper range
vinflist=[[3,4,5,6,6.5,7,8,9,10,11,12,13],[3,4,5,6,6.5,7,8,9,10,12.5,13,14,15,16,17],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,18,18.5,19,20,22,24],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,19,20,21,22,23,25,26,27,28]]#,20,22.5,25,27.5]
BEMT_list =[[],[],[],[]]
T = [[],[],[],[]]
C = [[],[],[],[]]
J = [[],[],[],[]]
nu = [[],[],[],[]]
CT = [[],[],[],[]]
CP = [[],[],[],[]]
T = [[],[],[],[]]
for k in range(len(RPM[l])):
    n_rot= RPM[l][k]/60
    for i in range(len(vinflist[k])):
        v_inf=vinflist[k][i]
        BEMT_list[k].append(iterativeBEMT(v_inf, 0, l,False))
        T[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[0])
        C[k].append(forces(BEMT_list[k][i][2],BEMT_list[k][i][3])[1])
        J[k].append(advance_ratio(v_inf, n_rot, l))
        nu[k].append(prop_eff(C[k][i], T[k][i]))
        CT[k].append(thrust_coefficient(T[k][i], n_rot, l))
        CP[k].append(power_coefficient(C[k][i], n_rot, l))


plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], nu[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],nu2[l][j],linestyle='--',color = color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Propeller efficiency $\eta$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\efficiency_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CT[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Ct[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Thrust coefficient $C_T$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Ct_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')

plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(len(RPM[l])):
    line1, = plt.plot(J[j], CP[j],label=f'Propeller {dim[l][0]}x{dim[l][1]} RPM:{RPM[l][j]}')
    color = line1.get_color()
    plt.plot(J2[l][j],Cp[l][j],linestyle='--',color=color)
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Power coefficient $C_P$ [-]")
plt.legend(fontsize=14)
plt.savefig(f"graphs\Cp_J{dim[l][0]}x{dim[l][1]}.pdf", format='pdf',bbox_inches='tight')
 

plt.show()


"----BEMT comparison of the plots for the different propellers----"


n_rot= 6000/60
vinflist = [[3,4,5,6,6.5,7,8,9,10,12.5,13,14,14.5,15.5,16],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,17.5,18,19,20],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,18,19,20,21,22,22.5],[3,4,5,6,6.5,7,8,9,10,12.5,15,16,17,19,20,21,22,24,26,27,28,29]]
BEMT_list =[[],[],[],[]]
T = [[],[],[],[]]
C = [[],[],[],[]]
J = [[],[],[],[]]
nu = [[],[],[],[]]
CT = [[],[],[],[]]
CP = [[],[],[],[]]
T = [[],[],[],[]]
for l in range(0,4):
    for i in range(len(vinflist[l])):
        v_inf=vinflist[l][i]
        BEMT_list[l].append(iterativeBEMT(v_inf, 0, l,False))
        T[l].append(forces(BEMT_list[l][i][2],BEMT_list[l][i][3])[0])
        C[l].append(forces(BEMT_list[l][i][2],BEMT_list[l][i][3])[1])
        J[l].append(advance_ratio(v_inf, n_rot, l))
        nu[l].append(prop_eff(C[l][i], T[l][i]))
        CT[l].append(thrust_coefficient(T[l][i], n_rot, l))
        CP[l].append(power_coefficient(C[l][i], n_rot, l))


plt.figure(figsize=(12,6))
plt.grid(True, linewidth=0.5, linestyle=':')
for j in range(0,4):
    line1, = plt.plot(J[j], nu[j],label=f'Propeller {dim[j][0]}x{dim[j][1]}')
ymin, ymax = plt.ylim()
plt.axvline(x=J9, color='r', linestyle='--', label='J for D = 9')
plt.text(J9, ymin, f'x = {J9:.3g}',verticalalignment='bottom', horizontalalignment='left',fontsize=14, color='red')
plt.axvline(x=J11, color='b', linestyle='--', label='J for D = 11')
plt.text(J11, ymin, f'x = {J11:.3g}',verticalalignment='bottom', horizontalalignment='left',fontsize=14, color='blue')
plt.xlabel("Advance ratio J [-]")
plt.ylabel("Propeller efficiency $\eta$ [-]")
plt.legend(fontsize=14)
plt.savefig("graphs\efficiency_J.pdf", format='pdf',bbox_inches='tight')


print("-------------------Part 3-------------------")

v_inf= 15 #m/s
T = 11 #N
Ttol = 0.005 #tolerance for convergence

"This section focus on searching an interval for each propeller were the rotation of the propeller allows us to have T=11N , v_inf=15m/s"

T_fct_v = [[],[],[],[]]
n_rot_list = [[],[],[],[]]      #
RPM_interval = [[],[],[],[]]    # Intervall of RPM where whe can reach 15 N at 15m/s 
for l in range(0,4):
    i= 4000
    Ti = 0 #trust estimator
    while Ti <= T :
        n_rot = i/60
        n_rot_list[l].append(i)
        BEMT_est = iterativeBEMT(v_inf,0,l,False)
        Ti = forces(BEMT_est[2],BEMT_est[3])[0]
        T_fct_v[l].append(Ti)
        i += 1000
    RPM_interval[l].append(n_rot_list[l][-2])
    RPM_interval[l].append(n_rot_list[l][-1])


plt.figure(figsize=(12,6))
for j in range(0,4):
    plt.plot(n_rot_list[j], T_fct_v[j],label=f'Propeller {dim[j][0]}x{dim[j][1]}')
plt.axhline(y=11, color='r', linestyle='--', label='T = 11 N')
plt.xlabel("[RPM]")
plt.ylabel("Thrust [N]")
plt.grid(linestyle=':')
plt.legend(fontsize=14)
plt.savefig("graphs\Operatingpoint11N.pdf", format='pdf',bbox_inches='tight')
plt.plot()

        
'This section focus on the convergence of the exact functionnning point at T=11N , v_inf=15m/s'

for l in range(0,4): # for all the propellers
    T_est = 0 
    n = 0 # Security variable
    n_rotmoins = RPM_interval[l][0]/60
    n_rotplus = RPM_interval[l][1]/60
    n_rot = (n_rotplus+n_rotmoins)/2
    while abs(T_est-T) > Ttol and n<20:
        BEMT_est = iterativeBEMT(v_inf,0,l,False)
        T_est = forces(BEMT_est[2],BEMT_est[3])[0]
        if T_est > T:
            n_rotplus = n_rot
            n_rot = (n_rotplus + n_rotmoins)/2
        else:
            n_rotmoins = n_rot
            n_rot = (n_rotplus + n_rotmoins)/2
        n +=1
    if n>= 20 :
        print(f"Did not converge for {l}")
    else :
        print(f'Vitesse rotation propeller {l} :        {n_rot*60}RPM')
        Eff_est = prop_eff(forces(BEMT_est[2],BEMT_est[3])[1],T_est)
        print(f'Efficiency propeller {l}:               {Eff_est}')
  


print("------------------Part 4------------------")


"The strategy in this part is to vary the global pitch of the propeller to maintain a constant rotation speed and a given power input for the change between 2 advance velocity "
"The strategy is identical to the on before but with the Collective Pitch and Power taking the place of the Rotationnal Speed and Thrust"

num_prop = 2 # number of the propeller chosen
n_rot = 8000/60 #Imposed rotation
Pm = 231.16696032 #Imposed mechanical power
Ptol = 0.05

col_p = 0  # This global variable is the collective picth, its value will change in the iterrative process to converge toward the horsepower wanted
col_p_list = []
velocity_list = [2,3,4,5,6,8,9,10,11,12,13,14,16,18,20,22,24,25,26]


for v in velocity_list: # for all the propellers
    v_inf = v
    Pm_est = 0 
    n = 0       # Security variable
    colp_moins = -40
    colp_plus = 40
    col_p = (colp_plus+colp_moins)/2
    while abs(Pm_est-Pm)>Ptol and n<20:
        BEMT_est = iterativeBEMT(v_inf,0,num_prop,False)
        Pm_est = absorbedpower(forces(BEMT_est[2],BEMT_est[3])[1])
        if Pm_est > Pm:
            colp_plus = col_p
            col_p = (colp_plus + colp_moins)/2
        else:
            colp_moins = col_p
            col_p = (colp_plus + colp_moins)/2
        n +=1
    if n>= 20 :
        print(f"Did not converge for {v} m/s")
        col_p_list.append(0)
    else :
        print(f'Picth angle at speed        :{col_p}')
        Eff_est = prop_eff(forces(BEMT_est[2],BEMT_est[3])[1],forces(BEMT_est[2],BEMT_est[3])[0])
        print(f'Efficiency at speed {v} m/s :{Eff_est}')
        col_p_list.append(col_p)#+pitch[num_prop][12]*180/np.pi
        

"Display the global pitch in fuction of advance velocity"


plt.figure(figsize=(12,6))
for v in velocity_list:
    plt.plot(velocity_list, col_p_list)
plt.xlabel(r"Speed  $v_{inf} [m.s^{-1}]$")
plt.ylabel(r" $Global pitch \; \theta $[°]")
plt.grid(linestyle=':')
plt.savefig("graphs\pitch_vs_speed.pdf", format='pdf',bbox_inches='tight')
plt.plot()
