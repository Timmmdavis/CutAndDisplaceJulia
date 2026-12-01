isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("2D stress intensity: curved and inclined cracks",
	"K1 and K2 from the tip elements (StressIntensity2D, displacement-based with the 0.798 calibration) for (1) a circular-arc crack under internal pressure and (2) a straight crack inclined 20° to x under remote tension σyy. Port of the MATLAB CutAndDisplace test StressIntensity2dTest.m.",
	reference="Shiah & Lin (2004) for the curved crack; Tada et al. (2000) for the inclined crack",
	setup=["Curved: arc of radius 3, chord from x = −1 to 1, 49 elements, pressure 1",
	       "Inclined: crack half-length 1 rotated 20°, 49 elements, σyy = 1",
	       "Full space: G = 1, ν = 0.25"])
using CutAndDisplaceJulia
(K,E,λ,ν,G)=CutAndDisplaceJulia.ElasticConstantsCheck(ShearModulus(1.0),PoissonsRatio(0.25))   # elastic constants
# ---- (1) curved crack under pressure
a=1.0; r=3.0                                                       # half chord, arc radius
x=collect(range(-a,a,length=50)); y=-sqrt.(r^2 .- x.^2)            # points on the arc
CrkHeight=maximum(y)-minimum(y)                                    # rise of the arc
(MidPoint,HalfLength,P1,P2,LineNormalVector)=CutAndDisplaceJulia.CreateElements2D(x,y)
n=size(MidPoint,1)
(Dn,Ds)=CutAndDisplaceJulia.SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,0.0,0.0,0.0;Tn=ones(n))  # pressure 1
Tip=CutAndDisplaceJulia.GetCrackTipElements2D(P1,P2)               # the two tip elements
(K1,K2)=CutAndDisplaceJulia.StressIntensity2D(Tip,Dn,Ds,HalfLength,G,ν)
(K1an,K2an)=CutAndDisplaceJulia.ShiahLin2004_StrIntCurvedCrack(1.0,CrkHeight,a)
TestReport.compare("curved crack K1 (both tips)",K1[Tip.>0],[K1an,K1an];tol="< 0.01",plot=false)
TestReport.compare("curved crack |K2| (both tips)",abs.(K2[Tip.>0]),[K2an,K2an];tol="< 0.01",plot=false)
Res1=[K1an;K1an;K2an;K2an].-[K1[Tip.>0];abs.(K2[Tip.>0])]
# ---- (2) inclined straight crack under σyy
θ=deg2rad(20); β=π/2-θ                                             # rotation, angle to the load
x0=collect(range(-1,1,length=50)); y0=zeros(50)
x=x0.*cos(θ).-y0.*sin(θ); y=x0.*sin(θ).+y0.*cos(θ)                 # rotated crack
(MidPoint,HalfLength,P1,P2,LineNormalVector)=CutAndDisplaceJulia.CreateElements2D(x,y)
(Dn,Ds)=CutAndDisplaceJulia.SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,0.0,1.0,0.0)    # σyy = 1
Tip=CutAndDisplaceJulia.GetCrackTipElements2D(P1,P2)
(K1,K2)=CutAndDisplaceJulia.StressIntensity2D(Tip,Dn,Ds,HalfLength,G,ν)
c=sin(β)*sqrt(pi*1.0); K1an=sin(β)*c; K2an=cos(β)*c                # Tada: σ sin²β √(πa), σ sinβ cosβ √(πa)
TestReport.compare("inclined crack K1 (both tips)",K1[Tip.>0],[K1an,K1an];tol="< 0.1",plot=false)
TestReport.compare("inclined crack |K2| (both tips)",abs.(K2[Tip.>0]),[K2an,K2an];tol="< 0.1",plot=false)
Res2=[K1an;K1an;K2an;K2an].-[K1[Tip.>0];abs.(K2[Tip.>0])]
if any(abs.(Res1).>0.01) || any(abs.(Res2).>0.1)                   # MATLAB tolerances
	error("2D stress intensities deviate from the analytical solutions")
end
