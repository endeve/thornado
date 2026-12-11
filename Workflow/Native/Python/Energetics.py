from CellAverages import CellAverage
import rcparams
import h5py as h5
import matplotlib.pyplot as plt
import os
import glob
import sys
import matplotlib.colors as colors
import numpy as np
from matplotlib.ticker import AutoMinorLocator, LogLocator, LogFormatterMathtext
import matplotlib.text as mtext

DirName = sys.argv[1]
DirName = DirName.removeprefix("../../../SandBox/dgExperiments_MHD_Relativistic_IDEAL/Output/")

ProblemName = sys.argv[2]

DataFiles = sorted(glob.glob(sys.argv[1] + '/' + sys.argv[2] + '_MagnetofluidFields*.h5'))
GeometryFile = sys.argv[1] + '/' + sys.argv[2] + '_GeometryFields_000000.h5'

gf = h5.File(GeometryFile, 'r')

X1 = gf['Spatial Grid']['X1'][:] * 1.0e5
X2 = gf['Spatial Grid']['X2'][:] * 1.0e5
X3 = gf['Spatial Grid']['X3'][:]

X1_C = gf['Spatial Grid']['X1_C'][:] * 1.0e5
X2_C = gf['Spatial Grid']['X2_C'][:] * 1.0e5
X3_C = gf['Spatial Grid']['X3_C'][:]

dX1  = gf['Spatial Grid']['dX1'][:] * 1.0e5
dX2  = gf['Spatial Grid']['dX2'][:] * 1.0e5
dX3  = gf['Spatial Grid']['dX3'][:]

q = 1.25
cL = 2.998 * 10**10

# Plotting limits

TimeLims   = [ 0.0, 5.0 ]
EnergyLims = [  1.00e+21, 1.00e+33 ]
DivLims    = [  1.00e+00, 1.00e+10 ]
GFGMLims   = [  7.50e-01, 2.50e+00 ]

if( np.size(dX1) > 1):
	nDim = 1
	if( np.size(dX2) > 1):
		nDim = 2
		if( np.size(dX3) > 1):
			nDim = 3

nNodes = int(np.size(X1)) // int(np.size(X1_C))

Psi    = gf['Geometry Fields']['Conformal Factor'][:,:,:]
Psi4   = Psi**4
Psi6   = Psi**6

Gm11   = CellAverage( nDim, nNodes, gf['Geometry Fields']['Spatial Metric Component (11)'][:,:,:] )
Gm22   = CellAverage( nDim, nNodes, gf['Geometry Fields']['Spatial Metric Component (22)'][:,:,:] )
Gm33   = CellAverage( nDim, nNodes, gf['Geometry Fields']['Spatial Metric Component (33)'][:,:,:] * 1.0e10 )
SqrtGm = CellAverage( nDim, nNodes, gf['Geometry Fields']['Sqrt Spatial Metric Determinant'][:,:,:] * 1.0e5 )
Alpha  = CellAverage( nDim, nNodes, gf['Geometry Fields']['Lapse Function'][:,:,:] )

nFiles = len(DataFiles)

Means = np.zeros((12,nFiles))

def int_total_1d(quant):
	int_total = 2.0 * np.pi * 2.5e4 * np.sum( dX1[:] * quant[0,0,:] * SqrtGm[0,0,:] )
	return int_total

def int_total_2d(quant):
	int_total = 2.0 * np.pi * np.sum( np.sum( dX1[:] * quant[:,:,:] * SqrtGm[:,:,:], axis = 2 ) * dX2[:], axis = 1 )[0]
	return int_total

Vol1D = int_total_1d( np.ones_like( SqrtGm[:,:,:] ) )
Vol = int_total_2d( np.ones_like( SqrtGm[:,:,:] ) )
#print( X1_C[-1] - X1_C[0] )
#print( X2_C[-1] - X2_C[0] )
VolChk   = np.pi * (X2_C[-1] - X2_C[0]) * (X1_C[-1]**2 - X1_C[0]**2)
Vol1DChk = np.pi * 2.5e4 * ( X1_C[-1]**2 - X1_C[0]**2 )

#print( Vol1D )
print( np.shape( Vol ) )
print( Vol )
#print( VolChk )
#print( Vol1DChk )

Times = np.zeros(nFiles)

iFile = 0
for file in DataFiles:

	f = h5.File(file, 'r')

	B1 = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Conserved']['Conserved Magnetic Field (1)'][:,:,:])
	B2 = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Conserved']['Conserved Magnetic Field (2)'][:,:,:])
	B3 = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Conserved']['Conserved Magnetic Field (3)'][:,:,:])
	IntE = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Primitive']['Internal Energy Density'][:,:,:])
	Chi  = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Conserved']['Divergence Violation Field'][:,:,:] * 1.0e5)

	D   = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Primitive']['Comoving Baryon Density'][:,:,:])
	V1  = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Primitive']['Three-Velocity (1)'][:,:,:] * 1.0e5)
	V2  = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Primitive']['Three-Velocity (2)'][:,:,:] * 1.0e5)
	V3  = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Primitive']['Three-Velocity (3)'][:,:,:])
	Div = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Diagnostic']['Div'][:,:,:]) * 1.0e-5

	VA  = CellAverage( nDim, nNodes, f['Magnetofluid Fields']['Auxiliary']['Alfven Speed'][:,:,:]) * 1.0e5

	AO = np.gradient( V3[:,:,:] * Alpha[:,:,:], X1_C[:], axis = 2 )
#	AO = np.gradient( V3[:,:,:], X1_C[:], axis = 2 )

	for i in range(0, int(np.size( X1_C ))):
		AO[:,:,i] = ( X1_C[i] / V3[:,:,i] ) * AO[:,:,i]
		#print( AO[0,0,i] )

	B1Sq   = Gm11[:,:,:] * B1[:,:,:]**2
	B2Sq   = Gm22[:,:,:] * B2[:,:,:]**2
	B3Sq   = Gm33[:,:,:] * B3[:,:,:]**2
	KE1    = D[:,:,:] * Gm11[:,:,:] * V1[:,:,:]**2 / 2.0
	KE2    = D[:,:,:] * Gm22[:,:,:] * V2[:,:,:]**2 / 2.0
	KE3    = D[:,:,:] * Gm33[:,:,:] * V3[:,:,:]**2 / 2.0
	AbsDiv = np.abs( Div[:,:,:] )
	LFGM   = ( 2.0 * np.pi / np.sqrt( q * ( 1 - ( q / 4.0 ) ) ) ) * VA[:,:,:] / V3[:,:,:]
	GFGM   = np.abs( AO[:,:,:] ) * V3[:,:,:] / 2.0
	MS_rp  = B1[:,:,:] * np.sqrt( Gm33[:,:,:] ) * B3[:,:,:]
	EChi   = Chi[:,:,:] * Chi[:,:,:] /  ( 2.0 * cL**2 )

	Means[0][iFile]  = int_total_2d( B1Sq ) / ( 2.0 * Vol )
	Means[1][iFile]  = int_total_2d( B2Sq ) / ( 2.0 * Vol )
	Means[2][iFile]  = int_total_2d( B3Sq ) / ( 2.0 * Vol )
	Means[3][iFile]  = int_total_2d( IntE ) / Vol
	Means[4][iFile]  = int_total_2d( KE1 ) / Vol
	Means[5][iFile]  = int_total_2d( KE2 ) / Vol
	Means[6][iFile]  = int_total_2d( KE3 ) / Vol
	Means[7][iFile]  = int_total_2d( AbsDiv ) / Vol
	Means[8][iFile]  = int_total_2d( LFGM ) / Vol
	Means[9][iFile]  = int_total_2d( MS_rp ) / Vol
	Means[10][iFile] = ( int_total_2d( GFGM ) / Vol ) * 1.0e-3
	Means[11][iFile] = int_total_2d( EChi ) / Vol

	Times[iFile] = f['Time'][0]

	print( 'File ' + str(iFile) + ' of ' + str(nFiles) )

	iFile = iFile + 1

# Fitting machinery (find way to do lims automatically?).

sl = np.zeros(6)
ic = np.zeros(6)
fg = np.zeros(6)

FitLimsTime = 2.5
FitLimsRad = [ 1.0e+20, 1.0e29 ]
FitLimsRot = [ 1.0e+20, 1.0e29 ]
FitLimsKVer = [ 1.0e+20, 1.0e+29 ]
FitLimsStress = [ 1.0e+20, 1.0e29 ]
FitLimsChi = [ 1.0e+20, 1.0e29 ]

RadFit = False
RotFit = False
KVerFit = False
StressFit = False
ChiFit    = False

IndexRad = np.nonzero( ( Means[0][:] > FitLimsRad[0] ) & ( Means[0][:] < FitLimsRad[1] ) & ( Times[:] > FitLimsTime ) )
IndexRot = np.nonzero( ( Means[2][:] > FitLimsRot[0] ) & ( Means[2][:] < FitLimsRot[1] ) & ( Times[:] > FitLimsTime ) )
IndexKVer = np.nonzero( ( Means[5][:] > FitLimsKVer[0] ) & ( Means[5][:] < FitLimsKVer[1] ) & ( Times[:] > FitLimsTime ) )
IndexStress = np.nonzero( ( np.abs( Means[9][:] ) > FitLimsStress[0] ) & ( np.abs( Means[9][:] ) < FitLimsStress[1] ) & ( Times[:] > FitLimsTime ) )
IndexChi = np.nonzero( ( np.abs( Means[11][:] ) > FitLimsChi[0] ) & ( np.abs( Means[11][:] ) < FitLimsChi[1] ) & ( Times[:] > FitLimsTime ) )


if( np.size(IndexRad) > 0 ):
	RadFit = True
	FitTimesRad  = Times[IndexRad[:]]
	FitMeansRad  = Means[0][IndexRad[:]]
	sl[0], ic[0] = np.polyfit( FitTimesRad, np.log(FitMeansRad), 1)
else:
	RadFit = False

if( np.size(IndexRot) > 0 ):
	RotFit = True
	FitTimesRot  = Times[IndexRot[:]]
	FitMeansRot  = Means[2][IndexRot[:]]
	sl[2], ic[2] = np.polyfit( FitTimesRot, np.log(FitMeansRot), 1)
else:
	RotFit = False

if( np.size(IndexStress) > 0 ):
	StressFit = True
	FitTimesStress  = Times[IndexStress[:]]
	FitMeansStress  = np.abs( Means[9][IndexStress[:]] )
	sl[3], ic[3] = np.polyfit( FitTimesStress, np.log(FitMeansStress), 1)
else:
	StressFit = False

if( np.size(IndexChi) > 0 ):
	ChiFit = True
	FitTimesChi  = Times[IndexChi[:]]
	FitMeansChi  = np.abs( Means[11][IndexChi[:]] )
	sl[4], ic[4] = np.polyfit( FitTimesChi, np.log(FitMeansChi), 1)
else:
	ChiFit = False

if( np.size(IndexKVer) > 0 ):
	KVerFit = True
	FitTimesKVer  = Times[IndexKVer[:]]
	FitMeansKVer  = np.abs( Means[5][IndexKVer[:]] )
	sl[5], ic[5] = np.polyfit( FitTimesKVer, np.log(FitMeansKVer), 1)
else:
	KVerFit = False

fg[:] = sl[:] / 2.0

fig, ax = plt.subplots(1, 1, figsize=(9,7))

ax.semilogy( Times[:], Means[0][:], 'r--', linewidth = 3.25, label = r'$\mathrm{B_r}$' )
ax.semilogy( Times[:], Means[1][:], 'g--', linewidth = 3.25, label = r'$\mathrm{B_z}$')
ax.semilogy( Times[:], Means[2][:], 'b--', linewidth = 3.25, label = r'$\mathrm{B_\phi}$' )
ax.semilogy( Times[:], Means[3][:], color = 'orange', linestyle = '-.', linewidth = 3.25, label = 'Thermal')
ax.semilogy( Times[:], Means[4][:], 'r:', linewidth = 3.25, label = r'$\mathrm{KE_r}$' )
ax.semilogy( Times[:], Means[5][:], 'g:', linewidth = 3.25, label = r'$\mathrm{KE_z}$')
ax.semilogy( Times[:], Means[6][:], 'b:', linewidth = 3.25, label = r'$\mathrm{KE_\phi}$' )
ax.semilogy( Times[:], np.abs( Means[9][:] ), 'k--', linewidth = 3.25, label = r'$\mathcal{M}_{r\phi}$' )

ax.yaxis.set_major_locator(LogLocator(base=10.0, subs=(1.0,), numticks = 100))
ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2,10), numticks = 100))
ax.yaxis.set_major_formatter(LogFormatterMathtext())
ax.xaxis.set_minor_locator(AutoMinorLocator(5))

ax.set_title( DirName, fontsize = 10 )
ax.set_ylabel( r'Mean Energy Density [$\mathrm{erg ~ cm^{-3}}$]' )
ax.set_xlabel( r'Time [$\mathrm{ms}$]' )
ax.set_ylim( EnergyLims )
ax.set_xlim( TimeLims )

if( RadFit ):
	ax.plot( FitTimesRad[:], np.exp( ic[0] ) * np.exp( sl[0] * FitTimesRad[:] ), color = 'red',  linestyle = '-', label = r'Rad. Fit: ' + f"{sl[0]:.2f}" + r'$\rightarrow \gamma$ = ' + f"{fg[0]:.2f}" + r"$~ \mathrm{ms}^{-1}$" )
if( RotFit ):
	ax.plot( FitTimesRot[:], np.exp( ic[2] ) * np.exp( sl[2] * FitTimesRot[:] ), color = 'blue', linestyle = '-', label = 'Rot. Fit: ' + f"{sl[2]:.2f}" + r'$\rightarrow \gamma$ = ' + f"{fg[2]:.2f}" + r"$~ \mathrm{ms}^{-1}$" )
if( StressFit ):
	ax.plot( FitTimesStress[:], np.exp( ic[3] ) * np.exp( sl[3] * FitTimesStress[:] ), color = 'black', linestyle = '-', label = 'Stress Fit: ' + f"{sl[3]:.2f}" + r'$\rightarrow \gamma$ = ' + f"{fg[3]:.2f}" + r"$~ \mathrm{ms}^{-1}$" )

figDiv, axDiv = plt.subplots(1, 1, figsize=(5,4.5))

if( True ):
	axDiv.semilogy( Times[:], Means[7][:], 'k-', linewidth = 3.25, label = r'$\mathrm{Div}$' )
	axDiv.set_ylim( DivLims )
	axDiv.set_xlim( TimeLims )
	axDiv.set_ylabel( r'Mean Abs. Divergence [$\mathrm{G ~ cm^{-1}}$]' )
	axDiv.set_ylabel( r'[$\mathrm{km}$]' )

lfgm_km_I = Means[8][0] / 1.0e5
Q = lfgm_km_I / (0.5 / 30)
gfgm = Means[10][0]

legend = ax.legend(bbox_to_anchor=(1.05,1), loc='upper left')
offset = mtext.OffsetFrom(legend, (0.0, 0.0))
run_string = r"$\Lambda_{\mathrm{FGM}} = $" + f"{lfgm_km_I:.2f}" + r"$~ \mathrm{km}$" "\n \n" r"Res - 0015x0030" "\n \n" r"$L_{z} = 0.5 ~ \mathrm{km}$" "\n \n" r"Q = " + f"{Q:.2f}" "\n \n" r"$\gamma_{\mathrm{FGM}} = $" + f"{gfgm:.2f}" + r"$~ \mathrm{ms}^{-1}$"
#run_string = r"$\lambda_{FGM} = $" + str(Means[8][0] / 1.0e5) + r"$~ \mathrm{km}$" "\n \n" r"Res - 0010x0010" "\n \n" r"$L_{z} = 0.2500 ~ \mathrm{km}$" "\n \n" r"$dz = 0.0277 ~ \mathrm{km}$" "\n \n" r"$Q = 7.6748$" "\n \n" r"$N_{chan.} = 1.1736$"
ax.annotate( run_string, xy = ( 0, -150 ), xycoords=offset, xytext = (0, -15), textcoords = "offset points", bbox=dict(boxstyle="round", fc = "w", ec = "gray" ) )
fig.tight_layout()
fig.savefig( './' + DirName + '_Energetics.svg', dpi = 250 )

legendDiv = axDiv.legend(bbox_to_anchor=(1.05,1), loc='upper left')
offsetDiv = mtext.OffsetFrom(legendDiv, (0.0, 0.0))
axDiv.annotate( run_string, xy = ( 0, -150 ), xycoords=offsetDiv, xytext = (0, -15), textcoords = "offset points", bbox=dict(boxstyle="round", fc = "w", ec = "gray" ) )
figDiv.tight_layout()
figDiv.savefig( './' + DirName + '_Divergence.png', dpi = 250 )

figL, axL = plt.subplots(1, 1, figsize=(10,7))

if( True ):
	axL.plot( Times[:], Means[8][:] / 1.0e5, 'k-', linewidth = 3.25, label = r'$\lambda_{\mathrm{FGM}}$' )
	axL.set_ylim( 0.0e+00, 1.0e+00 )
	axL.set_xlim( TimeLims )
	axL.set_xlabel( r'[$\mathrm{ms}$]' )
	axL.set_ylabel( r'[$\mathrm{km}$]' )

legendL = axDiv.legend(bbox_to_anchor=(1.05,1), loc='upper left')
offsetL = mtext.OffsetFrom(legendDiv, (0.0, 0.0))
axL.annotate( run_string, xy = ( 0, -150 ), xycoords=offsetL, xytext = (0, -15), textcoords = "offset points", bbox=dict(boxstyle="round", fc = "w", ec = "gray" ) )
figL.tight_layout()
figL.savefig( './' + DirName + '_LFGM.png', dpi = 250 )

figG, axG = plt.subplots(1, 1, figsize=(10,7))

if( True ):
	axG.plot( Times[:], Means[10][:], 'k-', linewidth = 3.25, label = r'$\gamma_{\mathrm{FGM}}$' )
	#axG.set_yscale( 'symlog', linthresh = 1.0e-10 )
	axG.set_ylim( GFGMLims )
	axG.set_xlim( TimeLims )
	axG.set_ylabel( r'[$\mathrm{ms^{-1}}$]' )
	axG.set_xlabel( r'Time [$\mathrm{ms}$]' )

#legendG = axDiv.legend(bbox_to_anchor=(0,1), loc='upper right')
#offsetG = mtext.OffsetFrom(legendDiv, (0.0, 0.0))
#axG.annotate( run_string, xy = ( 0, -1 ), xycoords=offsetL, xytext = (0, -1), textcoords = "offset points", bbox=dict(boxstyle="round", fc = "w", ec = "gray" ) )
figG.tight_layout()
figG.savefig( './' + DirName + '_GFGM.png', dpi = 250 )
