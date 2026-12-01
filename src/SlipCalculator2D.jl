function SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,Sxx,Syy,Sxy;Tn=0.0,Ts=0.0,µ=nothing,Sf=0.0,HSFlag=0)
# SlipCalculator2D: Opening (Dn) and shear (Ds) on 2D line elements loaded by remote stresses
#                   and/or tractions, with or without friction. Port of SlipCalculator2d.m
#                   (options 'B' and 'C') and LinearCompFrictionSolver2d.m (Kaven et al. 2012 LCP).
#
# usage #1 (traction-free cracks under remote stress, + optional extra tractions):
# (Dn,Ds)=SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,Sxx,Syy,Sxy)
# usage #2 (frictional, cracks cannot interpenetrate):
# (Dn,Ds)=SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,Sxx,Syy,Sxy;µ=0.6,Sf=0.0)
#
# Arguments: (input)
# MidPoint,HalfLength,LineNormalVector - from CreateElements2D
# ν,G               - Poisson's ratio and shear modulus
# Sxx,Syy,Sxy       - remote stress, a scalar or one value per element (tension positive)
# Tn,Ts             - extra normal/shear traction on each element (keyword, default 0)
# µ,Sf              - friction coefficient and cohesion (keyword; µ=nothing: no friction)
# HSFlag            - 1 half space, 0 full space (keyword)
#
# Arguments: (output)
# Dn,Ds             - opening and shear displacement discontinuity of each element
#                     (Ds positive = left lateral, MATLAB convention)
#
#  Author: Tim Davis (MATLAB original), Julia port 2026

n=size(MidPoint,1)                                                 # number of elements
CosAx=LineNormalVector[:,1]; CosAy=LineNormalVector[:,2]           # element normals
Sxx=zeros(n).+Sxx; Syy=zeros(n).+Syy; Sxy=zeros(n).+Sxy            # stresses as one value per element
(Tx,Ty)=TractionVectorCartesianComponents2D(Sxx,Syy,Sxy,CosAx,CosAy)   # traction vector on each element
(TnR,TsR)=CalculateNormalShearTraction2D(Tx,Ty,CosAx,CosAy)        # resolved normal and shear traction
TnR=TnR.+Tn; TsR=TsR.+Ts                                           # add any extra tractions
(DnTn,DnTs,DsTn,DsTs)=CalculateInfluenceMatrices2D(MidPoint,HalfLength,LineNormalVector,ν,G,HSFlag)  # influences
A=[-DnTn -DsTn;                                                    # rows 1:n  - normal traction balance
   -DnTs -DsTs]                                                    # rows n+1:2n - shear traction balance
B=[TnR; TsR]                                                       # remote tractions to cancel
if µ===nothing                                                     # ---- no friction: one linear solve
	D=A\B                                                           # [Dn; Ds]
	return D[1:n],D[n+1:2n]
end
# ---- friction: Kaven et al. (2012) linear complementarity problem, as LinearCompFrictionSolver2d.m
Scl=(mean(HalfLength)/G)*100                                       # scaling that helps the LCP solver
A=A.*Scl                                                           # scaled influence matrix
D=A\B                                                              # frictionless (scaled) solution
C=inv(A)                                                           # compliance: displacement from traction
L1=1:n; L2=n+1:2n                                                  # normal / shear blocks
CDnTn=C[L1,L1]; CDsTn=C[L2,L1]                                     # opening & shear from normal traction
CDnTs=C[L1,L2]; CDsTs=C[L2,L2]                                     # opening & shear from shear traction
Mu=zeros(n).+µ; Sfv=zeros(n).+Sf                                   # friction and cohesion per element
dMU=Diagonal(Mu); ID=Matrix(1.0I,n,n); ZE=zeros(n,n)               # helper blocks
a=[(CDnTn-CDnTs*dMU) CDnTs ZE;                                     # LCP matrix [y]=[a][x]+[b] (Kaven 2012)
   (CDsTn-CDsTs*dMU) CDsTs ID;
   (2*dMU)           -ID   ZE]
b=[(D[L1]-(CDnTs*Sfv));                                            # LCP vector
   (D[L2]-(CDsTs*Sfv));
   (2*Sfv)]
(Vects,Arrys,Flts,Ints,Mats,Bls,IntArrys)=FischerNewton.InitArrays(3n)   # work arrays for the solver
x=FischerNewton.fischer_newton(a,b,Vects,Arrys,Flts,Ints,Mats,Bls,IntArrys)  # solve the LCP
y=a*x+b                                                            # complementary variables
Dn=y[L1]                                                           # opening (≥0)
Ds=y[L2]-x[2n+1:3n]                                                # shear = positive part - negative part
return Dn.*Scl,Ds.*Scl                                             # undo the scaling
end
