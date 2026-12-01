function StressIntensity2D(EndElsLoc,Dn,Ds,HalfLength,G,ν)
# StressIntensity2D: Mode I and II stress intensity at 2D crack tips from the displacement
#                   discontinuity of the tip element (plane strain). Port of StressIntensity2d.m:
#                   K = D * 0.798 √π E / (4 (1-ν²) √(2a)), with 0.798 the calibration of the
#                   constant-displacement tip element; K2 has its sign flipped as in MATLAB.
#
# usage:
# (K1,K2)=StressIntensity2D(EndElsLoc,Dn,Ds,HalfLength,G,ν)
#
# Arguments: (input)
# EndElsLoc         - from GetCrackTipElements2D (>0 at tip elements)
# Dn,Ds             - opening and shear of each element
# HalfLength        - element half lengths
# G,ν               - shear modulus and Poisson's ratio
#
# Arguments: (output)
# K1,K2             - stress intensities, non-zero only on tip elements
#
#  Author: Tim Davis (MATLAB original), Julia port 2026

E=2*G*(1+ν)                                                        # Young's modulus
Tip=EndElsLoc.>0                                                   # tip elements
K1=zeros(length(Dn)); K2=zeros(length(Dn))                         # zero everywhere else
Eq=(0.798*sqrt(pi)*E)./(4*(1-ν^2).*sqrt.(2 .*HalfLength[Tip]))     # D -> K factor for each tip element
K1[Tip]=Dn[Tip].*Eq                                                # mode I from opening
K2[Tip]=-Ds[Tip].*Eq                                               # mode II from shear (sign as MATLAB)
return K1,K2
end
