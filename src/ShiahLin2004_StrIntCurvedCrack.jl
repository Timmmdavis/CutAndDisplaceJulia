function ShiahLin2004_StrIntCurvedCrack(Pressure,CrkHeight,HalfLength)
# ShiahLin2004_StrIntCurvedCrack: K1 and K2 at the tips of a pressurised circular-arc crack
#                   (Shiah & Lin 2004), as used by the MATLAB StressIntensity2dTest.m.
#
# usage:
# (K1,K2)=ShiahLin2004_StrIntCurvedCrack(Pressure,CrkHeight,HalfLength)
#
#  Author: Tim Davis (MATLAB original), Julia port 2026

K1=sqrt(pi*HalfLength)*sqrt(1-CrkHeight^2)/(1+CrkHeight^2)*Pressure   # mode I
K2=sqrt(pi*HalfLength)*(CrkHeight/(1+CrkHeight^2))*Pressure           # mode II
return K1,K2
end
