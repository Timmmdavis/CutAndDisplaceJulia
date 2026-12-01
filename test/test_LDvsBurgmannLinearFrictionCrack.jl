isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("2D crack with friction increasing along it vs Bürgmann et al.",
	"A straight 2D crack sheared by a remote shear stress; its frictional strength (cohesion) grows linearly from the centre. The slip from the 2D friction solver (Kaven et al. 2012 LCP in SlipCalculator2D) must match Bürgmann's profile for both shear directions. Port of the MATLAB CutAndDisplace test Burgmann1994_LinearFrictionCrack_Test.m.",
	reference="Bürgmann et al. (1994): slip on a crack with linearly increasing friction",
	setup=["Crack from x = −1 to 1 on y = 0, 198 line elements",
	       "Remote shear σxy = ±1",
	       "Friction: μ = 0, cohesion Sf rising linearly from 0 at the centre to 1 at the tips",
	       "Full space: G = 1, ν = 0.25"])
using CutAndDisplaceJulia
(K,E,λ,ν,G)=CutAndDisplaceJulia.ElasticConstantsCheck(ShearModulus(1.0),PoissonsRatio(0.25))   # elastic constants
x=collect(range(-1,1,length=199)); y=zeros(199)                    # 199 points -> 198 elements
(MidPoint,HalfLength,P1,P2,LineNormalVector)=CutAndDisplaceJulia.CreateElements2D(x,y)          # the elements
n=size(MidPoint,1)                                                 # number of elements
Sfa=collect(range(0,1,length=n÷2)); Sf=[reverse(Sfa);Sfa]          # cohesion 0 at the centre, 1 at the tips
(Dn,Ds)=CutAndDisplaceJulia.SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,0.0,0.0,1.0;µ=0.0,Sf=Sf)    # +shear
(DnN,DsN)=CutAndDisplaceJulia.SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,0.0,0.0,-1.0;µ=0.0,Sf=Sf) # −shear
Slip=CutAndDisplaceJulia.Burgmann1994_FractureLinearFrictionSlipProfile(G,ν,1.0,MidPoint[:,1],1.0)   # analytical
TestReport.compare("slip, σxy = +1",abs.(Ds),abs.(Slip);x=MidPoint[:,1],xlabel="x",ylabel="|slip|",tol="< 0.12 (as MATLAB)")
TestReport.compare("slip, σxy = −1",abs.(DsN),abs.(Slip);x=MidPoint[:,1],xlabel="x",ylabel="|slip|",tol="< 0.12 (as MATLAB)",plot=false)
R1=maximum(abs.(abs.(Slip).-abs.(Ds))); R2=maximum(abs.(abs.(Slip).-abs.(DsN)))   # max residuals
TestReport.value("max residual, +shear",R1;tol="< 0.12"); TestReport.value("max residual, −shear",R2;tol="< 0.12")
if R1>0.12 || R2>0.12                                              # MATLAB tolerance
	error("2D friction solver does not match Bürgmann et al.")
end
if maximum(abs.(Dn))>1e-6                                          # no opening under pure shear
	error("2D friction solver opened a crack under pure shear")
end
