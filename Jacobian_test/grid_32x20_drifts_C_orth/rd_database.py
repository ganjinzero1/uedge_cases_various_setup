#
from uedge import *
from uedge.hdf5 import *

# Set the geometry
bbb.mhdgeo = 1 		#use MHD equilibrium
#!rm -f aeqdsk neqdsk		#change names of MHD eqil. files 
#!cp aeqdskd3d aeqdsk		# (Cannot tab or indent these 3 lines)
#!cp neqdskd3d neqdsk
flx.psi0min1 = 0.9#0.97		#normalized flux on core bndry
flx.psi0min2 = 0.99#0.985		#normalized flux on pf bndry
flx.psi0sep = 1.0001	#normalized flux at separatrix
flx.psi0max = 1.047#1.05		#normalized flux on outer wall bndry
bbb.ngrid = 1		#number of meshes (always set to 1)
com.nxleg[0,0] = 8#16#18#36		#pol. mesh pts from inner plate to x-point
com.nxcore[0,0] = 8#16#24#36	#pol. mesh pts from x-point to top on inside
com.nxcore[0,1] = 8#16#24#40	#pol. mesh pts from top to x-point on outside
com.nxleg[0,1] = 8#16#18#26		#pol. mesh pts from x-point to outer plate
com.nysol[0] = 12#16#20		#rad. mesh pts in SOL
com.nycore[0] = 8#14#16		#rad. mesh pts in core
#	alfcy = 2.5		#factor concentrating mesh near separatrix
#com.nxomit = 59		#only consider half-space btwn outer mp & plate
flx.alfcy = 3.5
grd.slpxt = 1.35


#..zml shorter legs
#grd.isspnew = 1         #user will supply strike points
#grd.isztest = [2,2]             #=0 rstrike sets end of leg
#                                #=2 zstrike sets end of leg
#grd.zstrike[0:2] = [0.35523,0.35523]

'''
com.ismmon=3
grd.iplate=1
exec(open('/home/zml/ssd2T/work/Differentiable_EDGE_Plasma_Modeling/slow_manifold/full_physics/grid_64x30_drifts_C/limiter_X.py').read())
com.isnonog=1

grd.nsmooth = 4
'''

# Finite-difference algorithms (upwind, central diff, etc.)
bbb.methn = 33		#ion continuty eqn
bbb.methu = 33		#ion parallel momentum eqn
bbb.methe = 33		#electron energy eqn
bbb.methi = 33		#ion energy eqn
bbb.methg = 33		#neutral gas continuity eqn

#..zml increase size, otherwise it converges very slow
bbb.lenpfac = 200
bbb.lfililut = 600
bbb.lenplufac = 800

# Boundary conditions
bbb.isnicore[0] = 3		#=1 sets density = ncore
bbb.ncore[0] = 1.e19#2.4e19	#hydrogen ion density on core
bbb.iflcore = 1		#set power to pcoree,i
bbb.pcoree = 1.5e6#3.5e6		#core elec power 
bbb.pcorei = 1.5e6#3.5e6		#core ion power
bbb.tedge = 2.		#fixed wall,pf Te,i if istewcon=1, etc
bbb.recycp[0] = 0.99 	#hydrogen recycling coeff at plates
bbb.isnwconi[0] = 4#3		#=0 for fniy=0
bbb.isnwcono[0] = 4#3
bbb.lyni = 0.1
bbb.isupwo[0] = 2
bbb.isupwi[0] = 2
bbb.isupwo[1] = 1
bbb.isupwi[1] = 1
bbb.lyup = 1.e5
bbb.isupcore = 1		#gives fmiy=0 on core bndry
bbb.istewc = 3
bbb.istiwc = 3
bbb.istepfc = 3
bbb.istipfc = 3
bbb.lyte = 0.05
bbb.lyti = 0.05
bbb.matwso = 1
bbb.matwsi = 1
bbb.recycw[0] = 0.99
bbb.recycm = -0.9#-0.95		#up(nx,,2) = -recycm*up(nx,,1)
bbb.isupss = 1		#=1 allows supersonic BC
#bbb.isfixlb = 2		#=1 sets symmetry BC at outer midplane (ix=0)
#..pumping
albi = 0.995
albo = 0.995
bbb.albdsi[0] = albi
bbb.albdso[0] = albo
bbb.ckinfl = 0.

#..zml add the tg equation
#exec(open('add_tg.py').read())

'''
# Transport coefficients
#bbb.allocate()
#bbb.nphygeo()
#yyc = com.yyc
#D_perp = 0.5
bbb.difni = 0.2#0.15
bbb.difni2 = 0.2#0.15
#Chi_e = 1.0
bbb.kye = 0.8#0.5
bbb.kyi = 0.8#0.5
'''

# Transport coefficients
bbb.allocate()
bbb.nphygeo()
yyc = com.yyc
D_perp = 0.5
bbb.difni = 0.0
bbb.difni2 = 0.0
Chi_e = 1.0
bbb.kye = 0.0
bbb.kyi = 0.0
D1 = 0.15#0.15#0.12#0.1
D2 = 0.3#0.8
D3 = 0.5
k1 = 0.5#.4
kcore = 0.2#0.35#0.4#0.5

import difH
#bbb.dif_use[com.ixpt1[0]+1:com.ixpt2[0]+1,:,0]=difH.difH_hr(yyc,jtanh = -0.01, jtanh2 = 0.008, jw = 0.001, jw2 = 0.001, d1 = 0.1, d2 = 0.5, d3 = 0.5)
bbb.dif_use[:,:,0]=difH.difH_hr(yyc,jtanh = -0.01, jtanh2 = 0.005, jw = 0.001, jw2 = 0.001, d1 = D1, d2 = D2, d3 = D3)
#bbb.dif_use[:com.ixpt1[0]+1,:com.iysptrx+1,0]=D_perp
#bbb.dif_use[com.ixpt2[0]+1:,:com.iysptrx+1,0]=D_perp
bbb.dif_use[:com.ixpt1[0]+1,:,0]=D_perp
bbb.dif_use[com.ixpt2[0]+1:,:,0]=D_perp
bbb.dif2_use = bbb.dif_use
#bbb.kye_use[com.ixpt1[0]+1:com.ixpt2[0]+1,:]=difH.kyeH_hr(yyc,jtanh = -0.01, jw = 0.001, chi_core=1., chi_edge=1., chi3=1., chi4=1., chi5=1.,j3 = 0.01, jsfar = 0.02)
bbb.kye_use[:,:]=difH.kyeH_hr(yyc,jtanh = -0.01, jw = 0.001, chi_core=kcore, chi_edge=k1, chi3=1., chi4=1., chi5=1.,j3 = 0.005, jsfar = 0.0136)
#bbb.kye_use[:com.ixpt1[0]+1,:com.iysptrx+1]=Chi_e
#bbb.kye_use[com.ixpt2[0]+1:,:com.iysptrx+1]=Chi_e
bbb.kye_use[:com.ixpt1[0]+1,:]=Chi_e
bbb.kye_use[com.ixpt2[0]+1:,:]=Chi_e
bbb.kyi_use[:,:] = bbb.kye_use[:,:]

bbb.parvis = 1.0		#parallel visc coefficent

# Flux limits
cfneutrallimit = 1.
bbb.flalfe = 0.21		#electron parallel thermal conduct. coeff
bbb.flalfi = 1.		#ion parallel thermal conduct. coeff
bbb.flalfv = 0.5		#ion parallel viscosity coeff
bbb.flalfgx = 1.		#neut. dens in poloidal direction
bbb.flalfgy = 1.		#neut. dens in radial direction
bbb.flalfvgx = 1.		#neut. momentum dens in poloidal direction
bbb.flalfvgy = 1.		#neut. momentum dens in radial direction
bbb.flalftgx = 1.		#neut. energy dens in poloidal direction
bbb.flalftgy = 1.		#neut. energy dens in radial direction
bbb.isplflxl = 0		#=0 turns off Te,i flux limiting at plates

# Background neutral source at very low density
bbb.ngbackg[0] = 1.e11

# Ion-electron recombination
bbb.isrecmon = 1

# Solver package
bbb.svrpkg = "nksol"	#Newton solver using Krylov method
bbb.premeth = "ilut"	#Solution method for precond. Jacobian matrix
bbb.mfnksol = 3

# Parallel neutral momentum equation
bbb.isupgon[0]=1
if (bbb.isupgon[0] == 1):
    bbb.isngon[0]=0
    com.ngsp=1
    com.nhsp=2
    bbb.ziin[com.nhsp-1]=0
    bbb.ineudif = 2

##..Carbon impurity with fixed fraction
bbb.isimpon = 2
bbb.allocate()
bbb.afracs = 0.01#1e-5#0.02

#..drifts and currents from the settings I used for Anisotropy runs
bbb.isphion = 1
bbb.b0 = 1.                    # =1 for normal direction of B-field
bbb.rsigpl=1.e-8                #anomalous cross-field conductivity
bbb.cfjhf=1.            #turn-on heat flow from current [bbb.fqp]
bbb.cfjve = 1.          #makes bbb.vex = vix - bbb.cfjve*bbb.fqx
bbb.jhswitch=0#1          #Joule Heating switch
bbb.cfjpy = 0.          #diamag. cur. in flx.y-direction
bbb.cfjp2 = 0.          #diamag. cur. in 2-direction
bbb.cfsigm = 1.0      #..zml: start with low parallel current, slowly increase
#
bbb.newbcl=1
bbb.newbcr=1            #Sheath BC [bee,i] from current equation
bbb.bcee = 5.           #..starting from 5 since 2+phi \approx 5.
#.. zml diamagnetic terms in currents
bbb.isfdiax =1.         #Factor to turn on (ExB+diamag.) contrib. to sheath
#bbb.isfdiax2 = 1.       #..coef for the diamag. term above
#
bbb.cfyef = 1.0         #ExB drift in flx.y-dir.
bbb.cf2ef = 1.0         #ExB drift in 2-dir.
bbb.cfydd = 0.          #Diamag. drift in flx.y-dir. [always=0]
bbb.cf2dd = 0.          #Diamag. drift in 2-dir. [always=0]
bbb.cfrd = 0.           #Resistive drift in flx.y and 2 dirs.
bbb.cfbgt = 0.          #Diamag. energy drift [always=0]
bbb.cfybf = 1.0              #turns on bbb.vycb - radial grad_B drift
bbb.cf2bf = 1.0              #turns on bbb.v2cb - perp grad_B drift [nearly pol]
bbb.cfqybf = 1.0             #turns on bbb.vycb contrib to radial current
bbb.cfq2bf = 1.0             #turns on bbb.v2cb contrib to perp["2"] current
#..modified
bbb.cfqybbo=1.     #turn off Grad B current on boundary
bbb.cfqydbo=0.     #use full diagmagetic current on boundary to force j_r=0

bbb.cfniybbo=1.   # use to avoid artificial source at core boundary
bbb.cfniydbo=0.   # use to avoid artificial source at core boundary
bbb.cfeeybbo=1.   # ditto
bbb.cfeeydbo=0.   # ditto
#bbb.cfeixdbo=1.   # turn on BXgrad(T) drift in plate BC
#bbb.cfeexdbo=1.   # turn on diamagnetic drift in plate BC
bbb.cfeixdbo=0.
bbb.cfeexdbo=0.
bbb.cftef=1.0     #turns on v2ce for toroidal velocity
bbb.cftdd=1.0     #turns on v2dd (diamag vel) for toloidal velocity
bbb.cfqym=1.0     #turns on inertial correction to fqy current
#
bbb.isnewpot = 1
bbb.rnewpot = 1.
#bbb.iphibcc = 0         #set bbb.phi[,1] uniform poloidally
bbb.iphibcc=3     # =3 gives ey=eycore on core bdry
bbb.iphibcwi=0    # set ey=0 on inner wall if =0
                  # phi(PF)=phintewi*te(ix,0) on PF wall if =1
bbb.iphibcwo=0    # same for outer wall
bbb.isutcore=2    # =1, set dut/dy=0 on iy=0 (if iphibcc=0)
                # =0, toroidal angular momentum=lzcore on iy=0 (iphibcc=0)
# Atomic data switches
com.istabon = 10        #=10 specifics hydrogen data file ehr2.dat
#.. switch on recombination  zml
bbb.isrecmon = 1
bbb.cfrecom = 1.0

#..additional pumping sink at the inner divertor wall, too cold
#..changed to D gas puffing
bbb.nwsor = 2
bbb.issorlb[bbb.nwsor-1] = 0
bbb.igspsoro[bbb.nwsor-1] = 1
bbb.igaso[bbb.nwsor-1] = 380.
bbb.xgaso[bbb.nwsor-1] = 2.1
bbb.wgaso[bbb.nwsor-1] = 1.0
bbb.albdso[bbb.nwsor-1] = albo
bbb.igspsori[bbb.nwsor-1] = 1
#bbb.igasi[bbb.nwsor-1] = 0.
#bbb.xgasi[bbb.nwsor-1] = 0.05
#bbb.wgasi[bbb.nwsor-1] = 0.1
bbb.albdsi[bbb.nwsor-1] = albi

'''
#..bypass
bbb.nwsor = 3
bbb.issorlb[bbb.nwsor-1] = 0
bbb.igspsoro[bbb.nwsor-1] = 1
bbb.igaso[bbb.nwsor-1] = 0.
bbb.xgaso[bbb.nwsor-1] = 0.05  #..inner midplane
bbb.wgaso[bbb.nwsor-1] = 0.1
bbb.albdso[bbb.nwsor-1] = albo
bbb.igspsori[bbb.nwsor-1] = 1
#bbb.igasi[bbb.nwsor-1] = 0.
#bbb.xgasi[bbb.nwsor-1] = 0.05
#bbb.wgasi[bbb.nwsor-1] = 0.1
bbb.albdsi[bbb.nwsor-1] = albi
'''

#..zml difference from singe version
bbb.iswflxlvgy = 1
bbb.iswflxltgy = 0#1   #..gas puff
#bbb.cfvgpy[1] = 1.

# Restart from a pfb savefile
bbb.restart = 1		#Begin from savefile, not estimated profiles
bbb.allocate()		#allocate space for savevariables

#..slow convergence solved
#bbb.numvarbwpad = 6*bbb.numvar#3*bbb.numvar

#..carbon here
exec(open('add_carbon.py').read())
exec(open('increase_carbon.py').read())
#exec(open('add_nitrogen_afterC.py').read())
#exec(open('add_nitrogen.py').read())

#..modify D and Chi near the X-pt
#exec(open('modify_DK_nearX.py').read())

#..
bbb.rtg2ti[1] = 0.5
bbb.istgcon[1] = 0.5
bbb.oldseec = 0
bbb.isoldalbarea = 0
bbb.lgmax[:] = 0.4
bbb.lgmax[1] = 0.4#0.1
bbb.lgtmax[:] = 0.4
#bbb.lgtmax[1] = 0.08
bbb.lgvmax = 0.4

bbb.rtg2ti[2] = 0.5
bbb.istgcon[2] = 0.5
bbb.lgmax[2] = 0.1#0.08#0.05#0.08
bbb.lgtmax[2] = 0.1#0.08#0.05

#bbb.lgmax[1] = 0.2 #..for pcoree = pcorei = 0.5 MW

#..problems of C when ng is getting close to bbb.ngbackg[1]
bbb.isngcore[1] = 1
bbb.ngcore[1] = 1.e12#1.e8

bbb.isngcore[2] = 1
bbb.ngcore[2] = 1.e12

'''
#..
bbb.albedorb[0,0] = 0.98
bbb.albedorb[1,0] = 0.98
bbb.albedolb[0,0] = 0.99
bbb.albedolb[1,0] = 0.99
#bbb.numvarbwpad = 6*bbb.numvar
'''

'''
#..
bbb.albedo_by_user = 1
bbb.albedoo = 0.998#0.995
bbb.albedoi = 1.
bbb.alblb = 1.
bbb.albrb = 1.
bbb.albrb[com.iysptrx+11] = 0.9
bbb.albrb[com.iysptrx+12] = 0.95
bbb.albedoo[:com.ixpt1[0]] = 0.98
'''

#..
bbb.kappamx = 100.

#
bbb.xlinc = 2
bbb.xrinc = 2
bbb.yinc = 2

hdf5_restore('pf_cliff.hdf5')

#grd.fuzz=2


