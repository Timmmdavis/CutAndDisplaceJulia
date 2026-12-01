isdefined(Main,:TestReport) || include(joinpath(@__DIR__,"TestReport.jl"))
TestReport.describe("2D friction solver: uniform friction, inclined cracks, invariance, wavy-fault contact conditions",
	"Checks of SlipCalculator2D with friction (Kaven et al. 2012 LCP). (1) A straight crack in compression and shear slips like a frictionless crack loaded by τ − µσn (Pollard & Segall), and K2 at its tips is (τ − µσn)√(πa). (2) Inclined cracks in uniaxial compression slip with the resolved τ − µσn and lock when it is negative. (3) Results scale with σa/G and do not depend on orientation. (4) On a wavy fault with stick, slip and opening (as in Ritz & Pollard 2012), every element satisfies its contact conditions: open faces are traction free, closed faces are compressive, slipping faces sit on the friction limit and stuck faces below it.",
	reference="Pollard & Segall (1987); Ritz, Mutlu & Pollard (2012), Computers & Geosciences; Kaven et al. (2012)",
	setup=["Crack from x = −1 to 1, 200 elements; G = 1, ν = 0.25",
	       "(1) σyy = −1, σxy = 1, µ = 0, 0.3, 0.6, 0.9",
	       "(2) σxx = −1, crack at 10°, 30°, 45°, 75° to x, µ = 0.6",
	       "(3) a = 1e−3 and 1e4 m, G = 30 GPa, rotated 37°, µ = 0.4",
	       "(4) y = A sin(2πx/λ), A/λ = 0.1, four wavelengths, 400 elements, σyy = −1, σxy = 1, µ = 0.6"])
using CutAndDisplaceJulia, Statistics
const CDJ2=CutAndDisplaceJulia
(K,E,λ,ν,G)=CDJ2.ElasticConstantsCheck(ShearModulus(1.0),PoissonsRatio(0.25))
PS(G,ν,Δ,x)=(2*(1-ν)/G).*sqrt.(max.(1 .- x.^2,0)).*Δ                 # Pollard & Segall profile, a = 1
x=collect(range(-1,1,length=201))
(M,H,P1,P2,N)=CDJ2.CreateElements2D(x,zeros(201)); In=abs.(M[:,1]).<0.9
# (1) uniform friction
for µ in (0.0,0.3,0.6,0.9)
	(Dn,Ds)=CDJ2.SlipCalculator2D(M,H,N,ν,G,0.0,-1.0,1.0;µ=µ)
	an=PS(G,ν,1-µ,M[:,1]); err=maximum(abs.(abs.(Ds[In]).-an[In]))/maximum(an)
	Tip=CDJ2.GetCrackTipElements2D(P1,P2); (K1,K2)=CDJ2.StressIntensity2D(Tip,Dn,Ds,H,G,ν)
	kerr=abs(maximum(abs.(K2))/((1-µ)*sqrt(pi))-1)
	TestReport.value("µ=$µ: slip error / max slip",err;tol="< 0.01"); TestReport.value("µ=$µ: K2 error",kerr;tol="< 0.005")
	(err>0.01 || kerr>0.005 || maximum(abs.(Dn))>1e-6) && error("uniform friction crack wrong for µ=$µ")
end
# (2) inclined cracks in uniaxial compression
for θd in (10,30,45,75)
	θ=deg2rad(θd); (Mi,Hi,~,~,Ni)=CDJ2.CreateElements2D(x.*cos(θ),x.*sin(θ))
	(Dn,Ds)=CDJ2.SlipCalculator2D(Mi,Hi,Ni,ν,G,-1.0,0.0,0.0;µ=0.6)
	Δ=max(sin(θ)*cos(θ)-0.6*sin(θ)^2,0.0); s=sqrt.(Mi[:,1].^2 .+ Mi[:,2].^2); an=PS(G,ν,Δ,s)
	err= Δ>0 ? maximum(abs.(abs.(Ds[In]).-an[In]))/maximum(an) : maximum(abs.(Ds))
	TestReport.value("θ=$(θd)°: slip error (relative, or absolute if locked)",err;tol="< 0.01")
	err>0.01 && error("inclined crack at $(θd)° wrong")
end
# (3) scale and orientation invariance
(Dn0,Ds0)=CDJ2.SlipCalculator2D(M,H,N,ν,G,0.0,-1.0,1.0;µ=0.4)
for (a,rot) in ((1e-3,0.0),(1e4,37.0))
	r=deg2rad(rot); c=cos(r); s=sin(r); R=[c -s; s c]; Sg=R*([0.0 1.0; 1.0 -1.0].*50e6)*R'
	(Mr,Hr,~,~,Nr)=CDJ2.CreateElements2D(x.*a.*c,x.*a.*s)
	(Dn,Ds)=CDJ2.SlipCalculator2D(Mr,Hr,Nr,ν,30e9,Sg[1,1],Sg[2,2],Sg[1,2];µ=0.4)
	err=maximum(abs.(abs.(Ds)./(50e6*a/30e9).-abs.(Ds0)))
	TestReport.value("a=$a, rotated $(rot)°: change in normalised slip",err;tol="< 1e-6")
	err>1e-6 && error("2D friction solve not scale/orientation invariant")
end
# (4) wavy fault: contact conditions on every element
xw=collect(range(-1,1,length=401)); (Mw,Hw,~,~,Nw)=CDJ2.CreateElements2D(xw,0.1*0.5 .* sin.(2pi .* xw ./ 0.5))
(Dn,Ds)=CDJ2.SlipCalculator2D(Mw,Hw,Nw,ν,G,0.0,-1.0,1.0;µ=0.6)
(DnTn,DnTs,DsTn,DsTs)=CDJ2.CalculateInfluenceMatrices2D(Mw,Hw,Nw,ν,G,0)
(Tx,Ty)=CDJ2.TractionVectorCartesianComponents2D(zeros(400),zeros(400).-1.0,zeros(400).+1.0,Nw[:,1],Nw[:,2])
(Tn,Ts)=CDJ2.CalculateNormalShearTraction2D(Tx,Ty,Nw[:,1],Nw[:,2])
Tn=Tn.+DnTn*Dn.+DsTn*Ds; Ts=Ts.+DnTs*Dn.+DsTs*Ds                    # total tractions after the solve
op=Dn.>1e-5; sl=(.!op).&(abs.(Ds).>1e-5); st=(.!op).&(.!sl)
e=maximum([maximum(abs.([Tn[op];Ts[op]]);init=0.0),maximum(max.(Tn[.!op],0.0);init=0.0),
           maximum(abs.(abs.(Ts[sl]).-0.6 .*abs.(Tn[sl]));init=0.0),maximum(max.(abs.(Ts[st]).-0.6 .*abs.(Tn[st]),0.0);init=0.0)])
TestReport.value("wavy fault: elements open / slipping / stuck","$(count(op)) / $(count(sl)) / $(count(st))")
TestReport.value("wavy fault: worst contact-condition violation",e;tol="< 1e-6")
(e>1e-6 || minimum(Dn)<-1e-8 || count(op)==0 || count(st)==0) && error("wavy fault contact conditions violated")
