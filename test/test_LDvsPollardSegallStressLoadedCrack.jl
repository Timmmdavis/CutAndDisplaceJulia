isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("2D crack opened by remote tension vs Pollard & Segall",
	"A straight 2D crack (constant-displacement line elements, SlipCalculator2D) in a full space is opened by remote tension normal to it. The opening must follow the elliptical profile of Pollard & Segall. Port of the MATLAB CutAndDisplace test PollardSegall1987_StressLoadedCrack_Test.m.",
	reference="Pollard & Segall (1987): opening of a crack under uniform remote stress",
	setup=["Crack from x = −1 to 1 on y = 0, 24 line elements (and 48 to check convergence)",
	       "Remote stress σyy = 0.01 (tension), σxx = σxy = 0",
	       "Full space: G = 1, ν = 0.25"])
using CutAndDisplaceJulia
(K,E,λ,ν,G)=CutAndDisplaceJulia.ElasticConstantsCheck(ShearModulus(1.0),PoissonsRatio(0.25))   # elastic constants
x=collect(range(-1,1,length=25)); y=zeros(25)                      # 25 points -> 24 elements
(MidPoint,HalfLength,P1,P2,LineNormalVector)=CutAndDisplaceJulia.CreateElements2D(x,y)          # the elements
(Dn,Ds)=CutAndDisplaceJulia.SlipCalculator2D(MidPoint,HalfLength,LineNormalVector,ν,G,0.0,0.01,0.0)  # σyy=0.01
(Opening,~)=CutAndDisplaceJulia.PollardSegall1987_FractureSlipProfile(G,ν,0.01,0.0,MidPoint[:,1],1.0)  # analytical
Res=abs.(Opening).-abs.(Dn.+Ds)                                    # residual at each element
Inner=abs.(MidPoint[:,1]).<0.9                                     # away from the tip elements
TestReport.compare("opening along the crack",Dn,Opening;x=MidPoint[:,1],xlabel="x",ylabel="opening Dn",tol="< 5% of max inside 0.9a")
TestReport.value("max residual / max opening (|x|<0.9), 24 elements",maximum(abs.(Res[Inner]))/maximum(Opening);tol="< 0.05")
# Same crack with twice the elements: constant-displacement elements converge ~1/n, so the error halves
x2=collect(range(-1,1,length=49)); y2=zeros(49)                    # 48 elements
(M2,H2,~,~,N2)=CutAndDisplaceJulia.CreateElements2D(x2,y2)
(Dn2,~)=CutAndDisplaceJulia.SlipCalculator2D(M2,H2,N2,ν,G,0.0,0.01,0.0)
(Op2,~)=CutAndDisplaceJulia.PollardSegall1987_FractureSlipProfile(G,ν,0.01,0.0,M2[:,1],1.0)
Err24=maximum(abs.(Res[Inner]))/maximum(Opening)                   # 24-element error
Err48=maximum(abs.(abs.(Op2).-abs.(Dn2))[abs.(M2[:,1]).<0.9])/maximum(Op2)   # 48-element error
TestReport.value("error ratio 48 / 24 elements",Err48/Err24;tol="< 0.6 (converges)")
if Err24>0.05 || Err48/Err24>0.6                                   # accurate and converging
	error("2D opening does not match Pollard & Segall")
end
