function TractionVectorCartesianComponents2D(Sxx,Syy,Sxy,CosAx,CosAy)
# TractionVectorCartesianComponents2D: Cartesian components of the traction vector on a plane with
#                   direction cosines CosAx,CosAy (Cauchy: t = σ n). Port of
#                   TractionVectorCartesianComponents2d.m. Works on vectors, or on matrices whose
#                   row i belongs to the plane with normal i (influence matrices).
#
# usage:
# (Tx,Ty)=TractionVectorCartesianComponents2D(Sxx,Syy,Sxy,CosAx,CosAy)
#
#  Author: Tim Davis (MATLAB original), Julia port 2026

Tx=Sxx.*CosAx .+ Sxy.*CosAy                                        # x component: σxx nx + σxy ny
Ty=Sxy.*CosAx .+ Syy.*CosAy                                        # y component: σxy nx + σyy ny
return Tx,Ty
end
