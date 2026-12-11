import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import h5py
from numpy import pi
from scipy.optimize import curve_fit
from matplotlib.ticker import AutoMinorLocator

G = 6.674 * 10**-8 # cm**3 g**-1 s**-2
c =  2.99792458 * 10**10 # cm / s

# [K] = g**-gamma_mo cm**(3 * gamma - 1) s**-2

gamma = 4.0 / 3.0
gamma_mo = 1.0 / 3.0
SolarMass = 1.989e+33

Params =  [1.44 * 10**6, 1.66 * 10**6, 4.897 * 10**14, 0.68, 3.2 * 10**13, 0.0, 0.00] #Less Relativistic

Filename = 'LR_zerorot'

rl = Params[0]
ru = Params[1]
rc = (rl + ru) / 2

K = Params[2]
M = Params[3] * SolarMass
rhol = Params[4]
Omega0 = Params[5]
alphaO = Params[6]

def lin(ln_x, ln_a, b):

	return ln_a + b * ln_x

def X(r):

	return (G * M) / (2.0 * r * c**2)

def psi(r):

	return (1.0 + X(r))

def dpsi(r):

	return -X(r) / r

def alpha(r):

	return (1.0 - X(r)) / (1.0 + X(r))

def dlnalpha(r):

	return (2.0 * X(r) / r) * (1.0 / (1.0 - X(r)**2))

def gamma33(r):

	return psi(r)**4 * r**2

def dgamma33(r):

	return 2.0 * r * psi(r)**4 + 4.0 * r**2 * psi(r)**3 * dpsi(r)

def Omega(r):

	return Omega0 * (r / rc)**alphaO

def W(r):

	return 1.0 / np.sqrt(1.0 - gamma33(r) * Omega(r)**2 / (alpha(r)**2 * c**2))

def Delta(r):

	return np.sqrt(-r**2 * Omega0**2 * (1.0 + X(r))**6 + c**2 * (1.0 - X(r))**2)

def p(r, rho):

	return K * rho**gamma

def analyticf_N(r):

	therml = rhol**gamma_mo
	gravl  = (G * M) / rl
	grav   = (G * M) / r
	rotl   = (rl**2 * Omega(rl)**2) \
			 / (2.0 * alphaO + 2.0)
	rot    = (r**2  * Omega(r)**2)   \
             / (2.0 * alphaO + 2.0)
	return therml + (gamma_mo / (K * gamma)) * (grav - gravl + rot - rotl)

def analyticf_GR_norot(r):

	const_GR = (1.0 / (1.0 + X(rl))) \
               * (rhol**gamma_mo * (1.0 - X(rl)) - (G * M / rl) * gamma_mo / (K * gamma))
	grav     = const_GR * (1.0 + X(r)) / (1.0 - X(r))
	therml   = (G * M / r) * (gamma_mo / (K * gamma)) * (1.0 / (1.0 - X(r)))
	return grav + therml

def analyticf_GR_constrot(r):

	const_GR = 4.0 * c**4 * (rhol**gamma_mo + gamma_mo * c**2 / (K * gamma)) \
               * (Delta(rl) / (1.0 + X(rl)))
	grav     = const_GR * (1.0 + X(r)) / (4.0 * c**4 * Delta(r))
	therml   = gamma_mo * c**2 / (K * gamma)
	return grav - therml

def analyticrho_N(r):

	return analyticf_N(r)**(1.0 / gamma_mo)

def analyticrho_GR_norot(r):

	return analyticf_GR_norot(r)**(1.0 / gamma_mo)

def analyticrho_GR_constrot(r):

	return analyticf_GR_constrot(r)**(1.0 / gamma_mo)

def q_N(r):

	grav = - G * M / r**2
	rot = r * Omega(r)**2
	return (1.0 / (gamma * K)) * (grav + rot)

def diffEq_N(r, f):

	return gamma_mo * q_N(r)

def q_GR(r):

	grav = dlnalpha(r)
	rot = Omega(r)**2 \
          * dgamma33(r) / (2.0 * alpha(r)**2 * c**2)
	return (W(r)**2 / gamma_mo) * (grav - rot)

def r_GR(r):

	grav = dlnalpha(r)
	rot = Omega(r)**2 \
          * dgamma33(r) / (2.0 * alpha(r)**2 * c**2)
	return (c**2 * W(r)**2 / (K * gamma)) * (rot - grav)

def diffEq_GR(r, f):

	return gamma_mo * r_GR(r) \
           - gamma_mo * q_GR(r) * f

def solve_N(r):

	f0 = [rhol**( gamma_mo )]

	sol = solve_ivp(fun = diffEq_N, t_span = (r[0],r[-1]), y0 = f0, method = 'DOP853',
    	            t_eval = r, atol = 1e-13, rtol = 1e-13)

	f = sol.y[0,:]

	rho = f**(1.0 / gamma_mo)

	return f, rho

def solve_GR(r):

	f0 = [rhol**( gamma_mo )]

	sol = solve_ivp(fun = diffEq_GR, t_span = (r[0],r[-1]), y0 = f0, method = 'DOP853',
    	            t_eval = r, atol = 1e-13, rtol = 1e-13)

	f = sol.y[0,:]

	rho = f**(1.0 / gamma_mo)

	return f, rho

def output(r, rho, filename, rel):

	file = h5py.File(rel + '_' + filename + '.h5', 'w')

	r_dset   = file.create_dataset("r",    r.shape, dtype = 'd')
	rho_dset = file.create_dataset("rho",  r.shape, dtype = 'd')
	p_dset   = file.create_dataset("pres", r.shape, dtype = 'd')
	V3_dset  = file.create_dataset("V3",   r.shape,  dtype = 'd')

	alpha_dset = file.create_dataset("alpha", r.shape, dtype = 'd')
	psi_dset   = file.create_dataset("psi",   r.shape, dtype = 'd')

	r_dset[:] = r
	rho_dset[:] = rho
	p_dset[:] = p(r, rho)
	V3_dset[:] = Omega(r) / alpha(r)

	if( rel == 'GR'):
		alpha_dset[:] = alpha(r)
		psi_dset[:] = psi(r)
	elif( rel == 'NR' ):
		alpha_dset[:] = 1.0
		psi_dset[:] = 1.0

#	alpha_dset[:] = np.ones(np.size(r))
#	psi_dset[:] = np.ones(np.size(r))

#	alpha_dset[:] = alpha(r)
#	psi_dset[:] = psi(r)

	# Instability criteria
#	qa = - r / Omega(r) * np.gradient( Omega(r)[:], r[:], axis = 0, edge_order = 2  )
#	qb = - ( r * alpha(r) / Omega(r) ) * np.gradient( Omega(r)[:] / alpha(r)[:], r[:], axis = 0, edge_order = 2 )
#
#	ga = qa[:] * Omega(r)[:] / 2.0
#	gb = qb[:] * V3_dset[:] / 2.0
#
#	plt.figure(1)
#	plt.plot(Omega(r)[:])
#	plt.plot(V3_dset[:])
#	#plt.show()
#
#	plt.figure(2)
#	plt.plot(qa[:])
#	plt.plot(qb[:])
#	#plt.show()
#
#	plt.figure(3)
#	plt.plot(ga[:])
#	plt.plot(gb[:])
#	#plt.show()

	file.close()

r = np.linspace( rl, ru, 10000 )

af_N = analyticf_N(r)
arho_N = analyticrho_N(r)

if (alphaO == 0.0 and Omega0 == 0.0):
	arho_GR = analyticrho_GR_norot(r)
	print('No Rotation')
elif(alphaO == 0.0 and Omega0 != 0.0):
	arho_GR = analyticrho_GR_constrot(r)
	print('Const. Rotation')
else:
	arho_GR = np.zeros(np.size(r))

rho_N  = solve_N(r)[1]
f_N    = solve_N(r)[0]
grav_N = - G * M / r
rho_GR = solve_GR(r)[1]
press = p(r, rho_N)
Orot = Omega(r)

#dpress = np.gradient( press, r )
#dgrav_N = np.gradient( grav_N, r )
#
#fig, ax1 = plt.subplots()
#ax1.plot(r / 10**5, arho_N / 10**13, 'k-', label=r'$\rho_{a} \; [10^{13} \; \mathrm{g} \; \mathrm{cm}^{-3}]$)')
##if (alphaO == 0.0): ax1.plot(r, arho_GR, 'k-', label = 'GR_A')
#ax1.plot(r / 10**5, rho_N / 10**13, 'g--', label=r'$\rho \; [10^{13} \; \mathrm{g} \; \mathrm{cm}^{-3}]$')
##ax1.plot(r, rho_GR, 'b--', label='GR')
#ax1.set_ylim( 1, 10 )
#ax1.xaxis.set_minor_locator(AutoMinorLocator(5))
#ax1.yaxis.set_minor_locator(AutoMinorLocator(5))
#ax1.set_xlabel( r'$\varpi \; [\mathrm{km}]$' )
#ax2 = ax1.twinx()
#ax2.plot(r / 10**5, grav_N / 10**19, 'k:', label = r'$\phi \; [10^{19} \; \mathrm{cgs}]$')
#ax1.plot(r / 10**5, press / 10**32, 'r-.', label = r'$P \; [10^{32} \; \mathrm{erg} \; \mathrm{cm}^{-3}]$')
#ax1.plot(r / 10**5, Orot / 10**3, 'm--', label = r'$\Omega \; [10^{3} \; \mathrm{s}^{-1}]$')
#ax2.set_ylim( -6.5, -5.65 )
#ax2.yaxis.set_minor_locator(AutoMinorLocator(5))
#ax1.legend(loc = 'upper left')
#ax2.legend(loc = 'upper right')
#fig.tight_layout()
##plt.show()
# #fig, ax1 = plt.subplots()
# #ax1.plot(r, rho_N / 10**13, 'k--', label='den')
# #ax1.plot(r, Omega(r) / 10**3, 'k-.', label='omega')
# #ax1.set_xlim(14.5e5, 16.5e5)
# #ax1.set_ylim(1.675, 3.225)
# #ax2 = ax1.twinx()
# #ax2.plot(r, - G * M * r**-1 / 10**19, 'k-', label='grav')
# #ax2.set_ylim(-6.425, -5.625)
# #fig.tight_layout()
##plt.show()
#
#fig2, ax3 = plt.subplots()
#ax3.plot( r / 10**5, dpress, 'k-', label = r'Press. Grad.')
#ax3.plot( r / 10**5, -rho_N * dgrav_N, 'g--', label = r'Newt. Grav. Grad.')
#ax3.plot( r / 10**5, -rho_GR * dgrav_N, 'g:', label = r'Newt-GR Grav. Grad.')
#ax3.legend()
#
#fig3, ax4 = plt.subplots()
#ax4.plot( r / 10**5, press / dpress / 10**5, 'k-', label = r'Press. SH')
#ax4.legend()
##plt.show()
#
#ln_r = np.log(r / rc)
#ln_rho_GR = np.log(rho_GR)
#ln_press = np.log(press)
#ln_rot = np.log(Orot)
#
#popt_ln_rho_GR, pcov_ln_rho_GR = curve_fit(lin, ln_r, ln_rho_GR)
#popt_ln_press,  pcov_ln_press  = curve_fit(lin, ln_r, ln_press )
#popt_ln_rot,    pcov_ln_rot    = curve_fit(lin, ln_r, ln_rot   )
#
#ln_rho_GR_a_fit, rho_GR_b_fit = popt_ln_rho_GR
#ln_press_a_fit,  press_b_fit  = popt_ln_press
#ln_rot_a_fit,    rot_b_fit    = popt_ln_rot
#
#rho_GR_a_fit = np.exp(ln_rho_GR_a_fit)
#press_a_fit  = np.exp(ln_press_a_fit)
#rot_a_fit    = np.exp(ln_rot_a_fit)
#
#print(f"Fitted parameters: a = {rho_GR_a_fit:.4e}, b = {rho_GR_b_fit:.4e}")
#print(f"Fitted parameters: a = {press_a_fit:.4e}, b = {press_b_fit:.4e}" )
#print(f"Fitted parameters: a = {rot_a_fit:.4e}, b = {rot_b_fit:.4e}"   )

output(r, rho_GR, Filename, 'GR')
