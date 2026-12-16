function CalculateInfluenceMatrices2D(MidPoint,HalfLength,LineNormalVector,ν,G,HSFlag)
# CalculateInfluenceMatrices2D: Traction influence matrices of 2D line elements on each other.
#                   Entry [i,j] is the traction on element i from a unit displacement
#                   discontinuity on element j. Port of CalculateInfluenceMatrices2d.m and
#                   CreateCoeffsLoop2d.m (stress part, full or half space).
#
# usage:
# (DnTn,DnTs,DsTn,DsTs)=CalculateInfluenceMatrices2D(MidPoint,HalfLength,LineNormalVector,ν,G,HSFlag)
#
# Arguments: (input)
# MidPoint,HalfLength,LineNormalVector - from CreateElements2D
# ν,G               - Poisson's ratio and shear modulus
# HSFlag            - 1 half space (free surface at y=0, y must be negative), 0 full space
#
# Arguments: (output)
# DnTn,DnTs         - normal and shear traction from unit opening Dn
# DsTn,DsTs         - normal and shear traction from unit shear Ds
#
# Diagonal (self effect of each element):
#   Full space: replaced by the analytical value DnTn = DsTs = -G/(π(1-ν)a), cross terms 0 (as MATLAB).
#   Half space: the self effect is that analytical full-space term PLUS the image (free-surface) part of
#               the element on itself. LD with HSFlag=1 already returns exactly this sum at the nudged
#               midpoint (its full-space part equals -G/(π(1-ν)a) to round-off), so the half-space
#               diagonal is kept as computed. (Before Dec 2026 it was overwritten by the full-space value,
#               which dropped the image part: a surface-breaking element was 69 % too stiff, the crack
#               mouth opening of a surface crack came out ~25 % of Tada's value and did not converge.)
#
#  Author: Tim Davis (MATLAB original), Julia port 2026; half-space diagonal fix Dec 2026

n=size(MidPoint,1)                                                 # number of elements
(size(HalfLength,1)==n && size(LineNormalVector,1)==n) ||
	error("MidPoint, HalfLength and LineNormalVector must have one row per element")
(HSFlag==0 || HSFlag==1) || error("HSFlag must be 0 (full space) or 1 (half space)")
CosAx=LineNormalVector[:,1]                                        # x direction cosine of each normal
CosAy=LineNormalVector[:,2]                                        # y direction cosine of each normal
Beta=atan.(CosAx,-CosAy)                                           # C&S element angle back from the normal

# Observation points: midpoints nudged a tiny bit off the element along -normal (as MATLAB). The nudge is
# 1e-12 m, or a few ulps of the coordinate if that is larger (so it is never lost to round-off far from
# the origin). The stresses are finite on the element, so the result does not depend on the nudge.
nudge=max.(1e-12,4 .*eps.(max.(abs.(MidPoint[:,1]),abs.(MidPoint[:,2]))))
x=MidPoint[:,1].-CosAx.*nudge
y=MidPoint[:,2].-CosAy.*nudge
if HSFlag==1
	any(MidPoint[:,2].>0) && error("Half space: element midpoints must have y <= 0")
	y=min.(y,0.0)                                                  # a nudge must not cross the free surface
end

# One LD call gives the stress from unit Ds AND unit Dn on every element (separate outputs)
Ones=ones(n)
(SxxDs,SyyDs,SxyDs,SxxDn,SyyDn,SxyDn)=LD(x,y,MidPoint[:,1],MidPoint[:,2],HalfLength,Beta,Ones,Ones,ν,G,0,1,HSFlag)
(DsTx,DsTy)=TractionVectorCartesianComponents2D(SxxDs,SyyDs,SxyDs,CosAx,CosAy)   # traction vectors (Ds)
(DnTx,DnTy)=TractionVectorCartesianComponents2D(SxxDn,SyyDn,SxyDn,CosAx,CosAy)   # traction vectors (Dn)
(DsTn,DsTs)=CalculateNormalShearTraction2D(DsTx,DsTy,CosAx,CosAy)  # normal/shear tractions (Ds)
(DnTn,DnTs)=CalculateNormalShearTraction2D(DnTx,DnTy,CosAx,CosAy)  # normal/shear tractions (Dn)

Lvl=G./(pi*(1-ν).*HalfLength)                                      # analytical full-space self-effect
if HSFlag==0
	for i=1:n                                                       # full space: exact diagonal (as MATLAB)
		DnTn[i,i]=-Lvl[i]                                            # opening -> normal traction
		DsTs[i,i]=-Lvl[i]                                            # shear -> shear traction
		DsTn[i,i]=0.0                                                # no cross terms on itself
		DnTs[i,i]=0.0
	end
else
	for i=1:n                                                       # half space: keep the computed diagonal
		ok=isfinite(DnTn[i,i]) && isfinite(DsTs[i,i]) && isfinite(DsTn[i,i]) && isfinite(DnTs[i,i])
		ok && continue
		# Safety net (not reached in tests): rebuild this element's diagonal as analytical full-space term
		# + image part, the image part from LD(half space) - LD(full space) at a point 1e-6 a off the element
		# (the image field is smooth there).
		d=1e-6*HalfLength[i]; xi=[MidPoint[i,1]-CosAx[i]*d]; yi=[min(MidPoint[i,2]-CosAy[i]*d,0.0)]
		e=(MidPoint[i:i,1],MidPoint[i:i,2],HalfLength[i:i],Beta[i:i],[1.0],[1.0])
		S1=LD(xi,yi,e...,ν,G,0,1,1); S0=LD(xi,yi,e...,ν,G,0,1,0)
		dS=S1.-S0
		(tx,ty)=TractionVectorCartesianComponents2D(dS[1],dS[2],dS[3],CosAx[i:i],CosAy[i:i]); (sn,ss)=CalculateNormalShearTraction2D(tx,ty,CosAx[i:i],CosAy[i:i])
		(tx,ty)=TractionVectorCartesianComponents2D(dS[4],dS[5],dS[6],CosAx[i:i],CosAy[i:i]); (nn,ns)=CalculateNormalShearTraction2D(tx,ty,CosAx[i:i],CosAy[i:i])
		DnTn[i,i]=-Lvl[i]+nn[1]; DnTs[i,i]=ns[1]
		DsTs[i,i]=-Lvl[i]+ss[1]; DsTn[i,i]=sn[1]
	end
end
return DnTn,DnTs,DsTn,DsTs
end