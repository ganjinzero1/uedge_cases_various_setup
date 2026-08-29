# This file runs a time-dependent case using dtreal.  First, obtain a converged
# solution for a (usually small) dtreal; xuedge must report iterm=1 at the end.
# Then adjust control parameters in rdinitdt; read this file, which reads rdinitdt.
# If a mistake is made, to restart this file without a Jacobian evaluation,
# be sure to reset iterm=1 (=> last step was successful)

# IMPORT UEDGE (assuming starting from ipython before any imports)
from uedge import *
        
# IMPORT HDF5 routines for saving solutions below
from uedge.hdf5 import *

#.. zml add option to quit a running session
  #.. if one wants to quit a running case with rdcontdt.py, do:
  #.. >> touch .quit in the current run directory. It searches if a file named '.quit' exists.
import os
import sys

# INITIALIZE PARAMS -- SHOULD BE DONE IN MASTER SCRIPT OR TERMINAL SESSION
# BEFORE INVOKING THIS SCRIPT
#execfile("rdinitdt.py")
#exec(open('rdinitdt.py').read())

'''
starttimer = time.time()
time_with_step = []
nfe_with_step = []
simtime_with_step = []
'''

no = 0;yes = 1
echo = no

#.. zml
quit = os.path.exists('./.quit')
if quit:
    print ('.quit exist, please remove it and do again')
    #sys.exit('.quit exist, please remove it and do again')
    #quit()
    #exit()
    raise SystemExit

# Set precisions of floating point output
###import print_options
###print_options.set_float_precision(4)

# Check if successful time-step exists (bbb.iterm=1)
if (bbb.iterm == 1):
    print ("Initial successful time-step exists")
    bbb.dtreal = bbb.dtreal*bbb.mult_dt #compensates dtreal divided by mult_dt below
else:
    print ("*---------------------------------------------------------*")
    print ("Need to take initial step with Jacobian; trying to do here")
    print ("*---------------------------------------------------------*")
    bbb.icntnunk = 0
    bbb.exmain()
    bbb.dtreal = bbb.dtreal*bbb.mult_dt #compensates dtreal divided by mult_dt below

if (bbb.iterm != 1):
    print ("*--------------------------------------------------------------*")
    print ("Error: converge an initial time-step first; then retry rdcontdt")
    print ("*--------------------------------------------------------------*")
    exit()

#..zml initial control
p_s = 170.  #.. baseline gas puff
#p_s = 1.e19  #.. baseline ncore
p_amp = 0.02 #.. varying amplitude 2%
#p_amp = 0.1
fHz = 2.
#fHz = 10**(0.1)
t_s = 0.
t_e = 6/fHz   #..2Hz for ~8 cycles so t = 8/2Hz
bbb.t_stop = 6/fHz

nx=com.nx;ny=com.ny;nisp=com.nisp;ngsp=com.ngsp;numvar=bbb.numvar
isteon=bbb.isteon
if (i_stor==0):
   ni_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")	# set time storage arrays
   up_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #vy_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #vycp_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #vydd_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #vyce_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #vycb_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #v2_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #v2cd_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #v2dd_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #v2ce_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #v2cb_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #fnix_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   #fniy_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,nisp),"d")
   te_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   ti_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   ng_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,ngsp),"d")
   #fngx_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,ngsp),"d")
   #fngy_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,ngsp),"d")
   #psorg_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,ngsp),"d")
   #psorcxg_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,ngsp),"d")
   #psorrg_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1,ngsp),"d")
   #feex_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #feey_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #feix_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #feiy_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   phi_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqx_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqp_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqxb_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqy_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqya_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqyb_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqym_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #fqyd_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   tim_stor = np.zeros((bbb.n_stor),"d")
   dtreal_stor = np.zeros((bbb.n_stor),"d")
   nfe_stor = np.zeros((bbb.n_stor),"l")
   dt_stor = (bbb.tstor_e - bbb.tstor_s)/(bbb.n_stor - 1)
   #..zml fnrm store
   fnrm_stor = np.zeros((bbb.n_stor),"d")
   prad_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   pradhyd_stor = np.zeros((bbb.n_stor,nx+1+1,ny+1+1),"d")
   #..pcoree pcorei
   p_stor = np.zeros((bbb.n_stor),"d")
   nc_stor = np.zeros((bbb.n_stor),"d")
   #..initializetion at i_stor = 0
   ni_stor[0,:,:,:] = bbb.nis[:,:,:]
   up_stor[0,:,:,:] = bbb.ups[:,:,:]
   #vy_stor[0,:,:,:] = bbb.vy[:,:,:]
   #vycp_stor[0,:,:,:] = bbb.vycp[:,:,:]
   #vydd_stor[0,:,:,:] = bbb.vydd[:,:,:]
   #vyce_stor[0,:,:,:] = bbb.vyce[:,:,:]
   #vycb_stor[0,:,:,:] = bbb.vycb[:,:,:]
   #v2_stor[0,:,:,:] = bbb.v2[:,:,:]
   #v2cd_stor[0,:,:,:] = bbb.v2cd[:,:,:]
   #v2dd_stor[0,:,:,:] = bbb.v2dd[:,:,:]
   #v2ce_stor[0,:,:,:] = bbb.v2ce[:,:,:]
   #v2cb_stor[0,:,:,:] = bbb.v2cb[:,:,:]
   #fnix_stor[0,:,:,:] = bbb.fnix[:,:,:]
   #fniy_stor[0,:,:,:] = bbb.fniy[:,:,:]
   te_stor[0,:,:] = bbb.tes[:,:]
   ti_stor[0,:,:] = bbb.tis[:,:]
   ng_stor[0,:,:,:] = bbb.ngs[:,:,:]
   #fngx_stor[0,:,:,:] = bbb.fngx[:,:,:]
   #fngy_stor[0,:,:,:] = bbb.fngy[:,:,:]
   #psorg_stor[0,:,:,:] = bbb.psorg[:,:,:]
   #psorcxg_stor[0,:,:,:] = bbb.psorcxg[:,:,:]
   #psorrg_stor[0,:,:,:] = bbb.psorrg[:,:,:]
   #feex_stor[0,:,:] = bbb.feex[:,:]
   #feey_stor[0,:,:] = bbb.feey[:,:]
   #feix_stor[0,:,:] = bbb.feix[:,:]
   #feiy_stor[0,:,:] = bbb.feiy[:,:]
   phi_stor[0,:,:] = bbb.phis[:,:]
   #fqx_stor[0,:,:] = bbb.fqx[:,:]
   #fqp_stor[0,:,:] = bbb.fqp[:,:]
   #fqxb_stor[0,:,:] = bbb.fqxb[:,:]
   #fqy_stor[0,:,:] = bbb.fqy[:,:]
   #fqya_stor[0,:,:] = bbb.fqya[:,:]
   #fqyb_stor[0,:,:] = bbb.fqyb[:,:]
   #fqym_stor[0,:,:] = bbb.fqym[:,:]
   #fqyd_stor[0,:,:] = bbb.fqyd[:,:]
   tim_stor[0] = 0.0
   dtreal_stor[0] = bbb.dtreal
   nfe_stor[0] = 0
   fnrm_stor[0] = 1e-8
   prad_stor[0,:,:] = bbb.prad[:,:]
   pradhyd_stor[0,:,:] = bbb.pradhyd[:,:]
   p_stor[0] = bbb.pcoree
   nc_stor[0] = bbb.igaso[1]#bbb.ncore[0]


i_stor = max(i_stor,1)			# set counter for storage arrays
bbb.dt_tot = max(bbb.dt_tot,0.)
nfe_tot = max(nfe_tot,0)
deldt_0 = bbb.deldt
isdtsf_sav = bbb.isdtsfscal

if (bbb.ipt==1 and bbb.isteon==1): 	# set ipt to te(nx,iysptrx+1) if no user value
   ipt = bbb.idxte[nx-1,com.iysptrx]  #note: ipt is local, bbb.ipt global

bbb.irev = -1         # forces second branch of irev in ii1 loop below
if (bbb.iterm == 1):  # successful initial run with dtreal
   bbb.dtreal = bbb.dtreal/bbb.mult_dt     # gives same dtreal after irev loop
else:                 # unsuccessful initial run; reduce dtreal
   bbb.dtreal = bbb.dtreal/(3*bbb.mult_dt) # causes dt=dt/mult_dt after irev loop
   
if (bbb.initjac == 0): bbb.newgeo=0
dtreal_sav = bbb.dtreal
bbb.itermx = bbb.itermxrdc
bbb.dtreal = bbb.dtreal/bbb.mult_dt	#adjust for mult. to follow; mult_dt in rdinitdt
bbb.dtphi = bbb.rdtphidtr*bbb.dtreal
neq=bbb.neq
svrpkg=bbb.svrpkg.tobytes().strip()
#
bbb.ylodt = bbb.yl
bbb.pandf1 (-1, -1, 0, bbb.neq, 1., bbb.yl, bbb.yldot)
fnrm_old = np.sqrt(sum((bbb.yldot[0:neq]*bbb.sfscal[0:neq])**2))
if (bbb.initjac == 1): fnrm_old=1.e20
print ("initial fnrm =",fnrm_old)

for ii1 in range( 1, bbb.ii1max+1):
   if (bbb.ismfnkauto==1): bbb.mfnksol = 3
   # adjust the time-step
   if (bbb.irev == 0):
      # Only used after a dt reduc. success. completes loop ii2 for fixed dt
      bbb.dtreal = min(3*bbb.dtreal,bbb.t_stop)	#first move forward after reduction
      bbb.dtphi = bbb.rdtphidtr*bbb.dtreal
      if (bbb.ismfnkauto==1 and bbb.dtreal > bbb.dtmfnk3): bbb.mfnksol = -3
      bbb.deldt =  3*bbb.deldt
   else:
      # either increase or decrease dtreal; depends on mult_dt
      bbb.dtreal = min(bbb.mult_dt*bbb.dtreal,bbb.t_stop)
      bbb.dtphi = bbb.rdtphidtr*bbb.dtreal
      if (bbb.ismfnkauto==1 and bbb.dtreal > bbb.dtmfnk3): bbb.mfnksol = -3
      bbb.deldt =  bbb.mult_dt*bbb.deldt
      
   bbb.dtreal = min(bbb.dtreal,bbb.dt_max)
   bbb.dtphi = bbb.rdtphidtr*bbb.dtreal
   if (bbb.ismfnkauto==1 and bbb.dtreal > bbb.dtmfnk3): bbb.mfnksol = -3
   bbb.deldt = min(bbb.deldt,deldt_0)
   bbb.deldt = max(bbb.deldt,bbb.deldt_min)
   nsteps_nk=1
   print ('--------------------------------------------------------------------')
   print ('--------------------------------------------------------------------')
   print (' ')
   print ('*** Number time-step changes = ',ii1,' New time-step = ', bbb.dtreal)
   print ('--------------------------------------------------------------------')

   bbb.itermx = bbb.itermxrdc
   if (ii1>1  or  bbb.initjac==1):	# first time calc Jac if initjac=1
      if (bbb.irev == 1):      # decrease in bbb.dtreal
         if (bbb.numrev < bbb.numrevjmax and \
            bbb.numrfcum < bbb.numrevjmax+bbb.numfwdjmax): #dont recom bbb.jac
            bbb.icntnunk = 1	
            bbb.numrfcum = bbb.numrfcum + 1
         else:                          # force bbb.jac calc, reset numrev
            bbb.icntnunk = 0
            bbb.numrev = -1		      # yields api.zero in next statement
            bbb.numrfcum = 0
         bbb.numrev = bbb.numrev + 1
         bbb.numfwd = 0
      else:  # increase in bbb.dtreal
         if (bbb.numfwd < bbb.numfwdjmax and \
            bbb.numrfcum < bbb.numrevjmax+bbb.numfwdjmax): 	#dont recomp bbb.jac
            bbb.icntnunk = 1
            bbb.numrfcum = bbb.numrfcum + 1
         else:
            bbb.icntnunk = 0			#recompute jacobian for increase dt
            bbb.numfwd = -1
            bbb.numrfcum = 0
         bbb.numfwd = bbb.numfwd + 1
         bbb.numrev = 0			#bbb.restart counter for dt reversals
      bbb.isdtsfscal = isdtsf_sav
      #bbb.ftol = min(bbb.ftol_dt, 0.01*fnrm_old)
      bbb.ftol = bbb.ftol_dt
      #..zml change control parameter before advancing in time
      exec(open('update_control_n.py').read())
      bbb.exmain() # take a single step at the present bbb.dtreal
      time_with_step.append(time.time() - starttimer)
      nfe_with_step.append(bbb.nfe[0,0])
      simtime_with_step.append(bbb.dt_tot)
      if (bbb.iterm == 1):
         bbb.dt_tot = bbb.dt_tot + bbb.dtreal
         nfe_tot = nfe_tot + bbb.nfe[0,0]
         bbb.ylodt = bbb.yl
         bbb.pandf1 (-1, -1, 0, bbb.neq, 1., bbb.yl, bbb.yldot)
         fnrm_old = np.sqrt(sum((bbb.yldot[0:neq-1]*bbb.sfscal[0:neq-1])**2))
         #if (bbb.dt_tot>=0.9999999*bbb.t_stop  or  fnrm_old<bbb.ftol_min):
         if (bbb.dt_tot>=0.9999999*bbb.t_stop):
            print (' ')
            print ('*****************************************************')
            print ('**  SUCCESS: frnm < bbb.ftol; or dt_tot >= t_stop  **')
            print ('*****************************************************')
            break
      if os.path.exists('./.quit'):   #.. zml quit if .quit file exists
         print ('jump from the inner loop because .quit')
         #sys.exit('quit because .quit is touched')
         #quit()
         #exit()
         #raise SystemExit
         quit = True
         break

   bbb.icntnunk = 1
   bbb.isdtsfscal = 0
   for ii2 in range( 1, bbb.ii2max+1): #take ii2max steps at the present time-step
      if (bbb.iterm == 1):
         bbb.itermx = bbb.itermxrdc
         #bbb.ftol = min(bbb.ftol_dt, 0.01*fnrm_old)
         bbb.ftol = bbb.ftol_dt
         #..zml change control parameter before advancing in time
         exec(open('update_control_n.py').read())
         bbb.exmain()
         time_with_step.append(time.time() - starttimer)
         nfe_with_step.append(bbb.nfe[0,0])
         simtime_with_step.append(bbb.dt_tot)
         if (bbb.iterm == 1):
            bbb.ylodt = bbb.yl
            bbb.pandf1 (-1, -1, 0, bbb.neq, 1., bbb.yl, bbb.yldot)
            fnrm_old = np.sqrt(sum((bbb.yldot[0:neq-1]*bbb.sfscal[0:neq-1])**2))
            print ("Total time = ",bbb.dt_tot,"; Timestep = ",bbb.dtreal)
            #print ("variable index ipt = ",ipt, " bbb.yl[ipt] = ",bbb.yl[ipt])
            print ('igas = ',bbb.igaso[1])
            #print ('ncore = ',bbb.ncore[0])
            print ('Te,osp = ',bbb.te[com.nx,com.iysptrx+1]/bbb.ev)
            print ('Te,isp = ',bbb.te[1,com.iysptrx+1]/bbb.ev)
            print ('Te,omp = ',bbb.te[bbb.ixmp,com.iysptrx+1]/bbb.ev)
            print ('Te,Xcore = ',bbb.te[com.ixpt1[0]+1,com.iysptrx]/bbb.ev)
            print ('Te,XLFSsol = ',bbb.te[com.ixpt2[0]+1,com.iysptrx+1]/bbb.ev)
            dtreal_sav = bbb.dtreal
            bbb.dt_tot = bbb.dt_tot + bbb.dtreal
            nfe_tot = nfe_tot + bbb.nfe[0,0]
            #hdf5_save(savefn)
            #if (bbb.dt_tot>=0.999999999999*bbb.t_stop  or  fnrm_old<bbb.ftol_min):
            if (bbb.dt_tot>=0.999999999999*bbb.t_stop):
               print (' ')
               print ('*****************************************************')
               print ('**  SUCCESS: frnm < bbb.ftol; or dt_tot >= t_stop  **')
               print ('*****************************************************')
               break
            print (" ")
##       Store variables if a storage time has been crossed
            #if (bbb.dt_tot >= dt_stor*i_stor and i_stor<=bbb.n_stor):
            if (i_stor<=bbb.n_stor):
               i_stor1 = i_stor-1
               ni_stor[i_stor1,:,:,:] = bbb.ni
               up_stor[i_stor1,:,:,:] = bbb.up
               #vy_stor[i_stor1,:,:,:] = bbb.vy
               #vycp_stor[i_stor1,:,:,:] = bbb.vycp
               #vydd_stor[i_stor1,:,:,:] = bbb.vydd
               #vyce_stor[i_stor1,:,:,:] = bbb.vyce
               #vycb_stor[i_stor1,:,:,:] = bbb.vycb
               #v2_stor[i_stor1,:,:,:] = bbb.v2
               #v2cd_stor[i_stor1,:,:,:] = bbb.v2cd
               #v2dd_stor[i_stor1,:,:,:] = bbb.v2dd
               #v2ce_stor[i_stor1,:,:,:] = bbb.v2ce
               #v2cb_stor[i_stor1,:,:,:] = bbb.v2cb
               #fnix_stor[i_stor1,:,:,:] = bbb.fnix
               #fniy_stor[i_stor1,:,:,:] = bbb.fniy
               te_stor[i_stor1,:,:] = bbb.te
               ti_stor[i_stor1,:,:] = bbb.ti
               ng_stor[i_stor1,:,:,:] = bbb.ng
               #fngx_stor[i_stor1,:,:,:] = bbb.fngx
               #fngy_stor[i_stor1,:,:,:] = bbb.fngy
               #psorg_stor[i_stor1,:,:,:] = bbb.psorg
               #psorcxg_stor[i_stor1,:,:,:] = bbb.psorcxg
               #psorrg_stor[i_stor1,:,:,:] = bbb.psorrg
               #feex_stor[i_stor1,:,:] = bbb.feex
               #feey_stor[i_stor1,:,:] = bbb.feey
               #feix_stor[i_stor1,:,:] = bbb.feix
               #feiy_stor[i_stor1,:,:] = bbb.feiy
               phi_stor[i_stor1,:,:] = bbb.phi
               #fqx_stor[i_stor1,:,:] = bbb.fqx
               #fqp_stor[i_stor1,:,:] = bbb.fqp
               #fqxb_stor[i_stor1,:,:] = bbb.fqxb
               #fqy_stor[i_stor1,:,:] = bbb.fqy
               #fqya_stor[i_stor1,:,:] = bbb.fqya
               #fqyb_stor[i_stor1,:,:] = bbb.fqyb
               #fqym_stor[i_stor1,:,:] = bbb.fqym
               #fqyd_stor[i_stor1,:,:] = bbb.fqyd
               tim_stor[i_stor1] = bbb.dt_tot
               nfe_stor[i_stor1] = nfe_tot
               dtreal_stor[i_stor1] = bbb.dtreal
               fnrm_stor[i_stor1] = fnrm_old  #..zml
               prad_stor[i_stor1,:,:] = bbb.prad
               pradhyd_stor[i_stor1,:,:] = bbb.pradhyd
               p_stor[i_stor1] = bbb.pcoree
               nc_stor[i_stor1] = bbb.igaso[1]#bbb.ncore[0]
               i_stor = i_stor + 1
   ##          End of storage section
      if os.path.exists('./.quit'):   #.. zml quit if .quit file exists
         print ('jump from the inner loop because .quit')
         #sys.exit('quit because .quit is touched')
         #quit()
         #exit()
         #raise SystemExit
         quit = True
         break
   if quit:   #.. zml
      print ('jump from the outer loop because .quit')
      break
      
   #if (bbb.dt_tot>=bbb.t_stop  or  fnrm_old<bbb.ftol_min): break   # need for both loops
   if (bbb.dt_tot>=bbb.t_stop): break
   bbb.irev = bbb.irev-1
   if (bbb.iterm != 1):	#print bad eqn, cut dtreal by 3, set irev flag
            ####### a copy of idtroub script ########################
      oldecho=echo
      echo=no
      # integer ii
      # real8 ydmax 
      scalfac = bbb.sfscal
      if (svrpkg != "nksol"): scalfac = 1/(bbb.yl + 1.e-30)  # for time-dep calc.
      ydmax = 0.999999999*max(abs(bbb.yldot*scalfac))
      itrouble = 0
      for ii in range(neq):
         if (abs(bbb.yldot[ii]*scalfac[ii]) > ydmax):
            itrouble=ii
            print ("** Fortran index of trouble making equation is:")
            print (itrouble+1)
            break
      print ("** Number of variables is:")
      print ("numvar = ", numvar)
      print (" ")
      iv_t = (itrouble).__mod__(numvar) + 1
      print ("** Troublemaker equation is:")
      print ("iv_t = ",iv_t)
      print (" ")
      print ("** Troublemaker cell (ix,iy) is:")
      print (bbb.igyl[itrouble,])
      print (" ")
      print ("** Timestep for troublemaker equation:")
      print (bbb.dtuse[itrouble])
      print (" ")
      print ("** yl for troublemaker equation:")
      print (bbb.yl[itrouble])
      print (" ")
      echo=oldecho
      ######## end of idtroub script ##############################

      if (bbb.dtreal < bbb.dt_kill):
          print (' ')
          print ('*************************************')
          print ('**  FAILURE: time-step < dt_kill   **')
          print ('*************************************')
          break
      bbb.irev = 1
      print ('*** Converg. fails for bbb.dtreal; reduce time-step by 3, try again')
      print ('----------------------------------------------------------------- ')
      bbb.dtreal = bbb.dtreal/(3*bbb.mult_dt)
      bbb.dtphi = bbb.rdtphidtr*bbb.dtreal
      if (bbb.ismfnkauto==1 and bbb.dtreal > bbb.dtmfnk3): bbb.mfnksol = -3
      bbb.deldt =  bbb.deldt/(3*bbb.mult_dt) 
      bbb.iterm = 1
if quit: print ('quit rdcontdt because .quit')  #.. zml
echo = yes
