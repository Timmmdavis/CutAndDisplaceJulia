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
#  Author: Tim Davis (MATLAB original), Julia port 2026

n=size(MidPoint,1)                                                 # number of elements
CosAx=LineNormalVector[:,1]                                        # x direction cosine of each normal
CosAy=LineNormalVector[:,2]                                        # y direction cosine of each normal
Beta=atan.(CosAx,-CosAy)                                           # C&S element angle back from the normal
x=MidPoint[:,1].-CosAx.*1e-12                                      # observation points: midpoints nudged
y=MidPoint[:,2].-CosAy.*1e-12                                      # a tiny bit off the element (as MATLAB)
Ones=ones(n); Zeros=zeros(n)                                       # unit / zero discontinuity on every element
(SxxDs,SyyDs,SxyDs,~,~,~)=LD(x,y,MidPoint[:,1],MidPoint[:,2],HalfLength,Beta,Ones,Zeros,ν,G,0,1,HSFlag)  # stress from unit Ds
(~,~,~,SxxDn,SyyDn,SxyDn)=LD(x,y,MidPoint[:,1],MidPoint[:,2],HalfLength,Beta,Zeros,Ones,ν,G,0,1,HSFlag)  # stress from unit Dn
(DsTx,DsTy)=TractionVectorCartesianComponents2D(SxxDs,SyyDs,SxyDs,CosAx,CosAy)   # traction vectors (Ds)
(DnTx,DnTy)=TractionVectorCartesianComponents2D(SxxDn,SyyDn,SxyDn,CosAx,CosAy)   # traction vectors (Dn)
(DsTn,DsTs)=CalculateNormalShearTraction2D(DsTx,DsTy,CosAx,CosAy)  # normal/shear tractions (Ds)
(DnTn,DnTs)=CalculateNormalShearTraction2D(DnTx,DnTy,CosAx,CosAy)  # normal/shear tractions (Dn)
Lvl=G./(pi*(1-ν).*HalfLength)                                      # analytical self-effect of an element
for i=1:n                                                          # replace the diagonal (as MATLAB):
	DnTn[i,i]=-Lvl[i]                                               # opening -> normal traction
	DsTs[i,i]=-Lvl[i]                                               # shear -> shear traction
	DsTn[i,i]=0.0                                                   # no cross terms on itself
	DnTs[i,i]=0.0
end
return DnTn,DnTs,DsTn,DsTs
end
