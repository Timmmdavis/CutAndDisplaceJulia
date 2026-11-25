#
# Test report: a web page with, for each test script, what it checks, the mesh, the boundary conditions, the
# analytical solution it is compared with, plots of computed vs analytical, the errors and whether it passed.
#
# The test scripts call TestReport.describe / mesh / compare / value / note. These do nothing unless the tests
# are run with the report on (julia --project -e 'using Pkg; Pkg.test(test_args=["--report"])', as CI does),
# so the tests run as before with Pkg.test. The page (index.html, with the figures inline as SVG) and a JUnit
# file (junit.xml, for the GitHub test summary) are written to test/report/ (or ENV["CDJ_REPORT_DIR"]).
#
module TestReport

using Test, Printf, LinearAlgebra, Statistics

const ON = Ref(false)

mutable struct Script
	file::String
	title::String
	what::String
	reference::String
	setup::Vector{String}
	items::Vector{Any}
	npass::Int
	nfail::Int
	errors::Vector{String}
	time::Float64
	skipped::Bool
	figtext::String
end
Script(file)=Script(file,"","","",String[],Any[],0,0,String[],0.0,false,"")
const Scripts=Script[]
Active()=ON[] && !isempty(Scripts)

#---------------------------------------------------------------------------------------------------------------
# Called from the test scripts
#---------------------------------------------------------------------------------------------------------------
"""
	TestReport.describe(title, what; reference="", setup=String[])

Title of the test, what it checks (a sentence or two), the analytical solution / reference it is compared with,
and the set-up (mesh, boundary conditions, elastic constants...) as a list of short lines.
"""
function describe(title, what; reference="", setup=String[])
	Active() || return nothing
	s=Scripts[end]; s.title=title; s.what=what; s.reference=reference; s.setup=collect(String,setup)
	return nothing
end

"""
	TestReport.mesh(P1,P2,P3; label="", field=nothing, fieldname="", view=:oblique)

A picture of a triangle mesh (corner points P1,P2,P3, n×3 each), optionally coloured by a value per triangle
(field). view=:oblique looks down at 30° (z up); view=:face looks straight at the mesh's best-fit plane.
"""
function mesh(P1,P2,P3; label="", field=nothing, fieldname="", view=:oblique)
	Active() || return nothing
	f=field===nothing ? nothing : Float64.(vec(field))
	push!(Scripts[end].items,(:mesh,label,Float64.(P1),Float64.(P2),Float64.(P3),f,fieldname,view))
	return nothing
end

"""
	TestReport.compare(name, computed, analytical; x=nothing, xlabel="", ylabel="", tol="", plot=true)

Computed vs analytical values (vectors of the same length). With x: both plotted against x (a profile);
without: computed plotted against analytical, with the 1:1 line. The largest absolute error, and that error
as a percentage of the largest analytical value, are listed. tol: the test's tolerance, as text. plot=false: only
the row in the results table.
"""
function compare(name, computed, analytical; x=nothing, xlabel="", ylabel="", tol="", plot=true)
	Active() || return nothing
	c=Float64.(vec(computed)); a=Float64.(vec(analytical))
	xv=x===nothing ? nothing : Float64.(vec(x))
	push!(Scripts[end].items,(:compare,name,c,a,xv,xlabel,ylabel,string(tol),plot))
	return nothing
end

"""
	TestReport.value(name, computed, expected=nothing; tol="")

A single number (and what it should be) for the results table.
"""
function value(name, computed, expected=nothing; tol="")
	Active() || return nothing
	push!(Scripts[end].items,(:value,name,computed,expected,string(tol)))
	return nothing
end

"""
	TestReport.note(text)

A remark shown with the results.
"""
function note(text)
	Active() || return nothing
	push!(Scripts[end].items,(:note,string(text)))
	return nothing
end

#---------------------------------------------------------------------------------------------------------------
# Running the scripts: each in its own test set, which records the results without stopping
#---------------------------------------------------------------------------------------------------------------
mutable struct RecordSet <: Test.AbstractTestSet
	description::String
	results::Vector{Any}
	n_passed::Int
end
RecordSet(desc::AbstractString; kw...)=RecordSet(desc,Any[],0)
Test.record(ts::RecordSet,r::Test.Pass)=(ts.n_passed+=1; r)
Test.record(ts::RecordSet,r)=(push!(ts.results,r); r)
function Test.finish(ts::RecordSet)
	Test.get_testset_depth()>0 && Test.record(Test.get_testset(),ts)
	return ts
end

function Count!(s,ts)
	if ts isa RecordSet || ts isa Test.DefaultTestSet
		s.npass+=ts.n_passed
		for r in ts.results; Count!(s,r); end
	elseif ts isa Test.Fail
		s.nfail+=1; push!(s.errors,sprint(show,ts))
	elseif ts isa Test.Error
		s.nfail+=1; push!(s.errors,first(sprint(show,ts),3000))
	end
end

"""
	TestReport.run(files; dir=@__DIR__) -> true if everything passed

Runs each test script (include, as runtests.jl does) with the report on, then writes the page and junit.xml.
"""
function run(files; dir=@__DIR__, write_page=true)
	ON[]=true
	for f in files
		s=Script(f); push!(Scripts,s)
		println("\t\033[1m\033[32mStarting\033[0m: $f")
		t0=time()
		ts=Test.@testset RecordSet "$f" begin
			Base.include(Main,joinpath(dir,f))
		end
		s.time=time()-t0
		Count!(s,ts)
		#Figures the test saved itself (the unit tests draw them when CairoMakie is loaded, see RunReport.jl)
		FigDir=joinpath(dir,"UnitTests","figures")
		if isdir(FigDir)
			#SaveTestFigure names each figure after its test script; only one written during this run counts
			png=joinpath(FigDir,splitext(basename(f))[1]*".png")
			isfile(png) && mtime(png)>=t0-1 && pushfirst!(s.items,(:image,png))
		end
		isempty(s.title) && HeaderComment!(s,joinpath(dir,f))
		#A script written with @test that ran none: it was skipped (it needs a package that is not loaded, e.g. BuildCGAL)
		s.skipped=s.npass+s.nfail==0 && occursin("@test",read(joinpath(dir,f),String))
		println("\t",s.skipped ? "SKIPPED" : s.nfail==0 ? "\033[1m\033[32mPASSED\033[0m" : "\033[1m\033[31mFAILED\033[0m",": $f ($(s.npass) passed, $(s.nfail) failed, $(round(s.time,digits=1)) s)")
	end
	write_page && WritePage(get(ENV,"CDJ_REPORT_DIR",joinpath(dir,"report")))
	return all(s->s.nfail==0,Scripts)
end

"""
	TestReport.WritePage(out)

Writes index.html, junit.xml and summary.md (a table for the GitHub job summary) to the folder out.
"""
function WritePage(out)
	mkpath(out)
	#the test figures go next to the page
	for s in Scripts, it in s.items
		it[1]==:image || continue
		mkpath(joinpath(out,"figures")); cp(it[2],joinpath(out,"figures",basename(it[2]));force=true)
	end
	write(joinpath(out,"index.html"),Page())
	write(joinpath(out,"junit.xml"),JUnit())
	write(joinpath(out,"summary.md"),Summary())
	println("Test report written to ",joinpath(out,"index.html"))
end

#A script that does not call describe: its title and description are its leading comment lines
#(the first line is the title, without the full stop)
function HeaderComment!(s,file)
	L=String[]
	for l in eachline(file)
		t=strip(l)
		startswith(t,"#") || (isempty(t) ? (isempty(L) ? continue : break) : break)
		push!(L,rstrip(replace(t,r"^#+\s?"=>"")))
	end
	while !isempty(L) && isempty(L[1]); popfirst!(L); end
	isempty(L) && return
	s.title=rstrip(L[1],'.')
	#Join wrapped lines back into sentences; keep list items ("- ...", "A) ...") on their own lines. The "Figure:"
	#part becomes the caption of the test's own figure.
	out=String[]
	for (k,l) in enumerate(L[2:end])
		if startswith(strip(l),"Figure")
			s.figtext=join(strip.(L[k+1:end])," ")
			break
		end
		t=strip(l)
		isempty(t) && (push!(out,""); continue)
		if isempty(out) || isempty(out[end]) || occursin(r"^(-|\*|[A-Z][0-9]?\)|[0-9]+[.)])\s",t) || endswith(out[end],":")
			push!(out,t)
		else
			out[end]*=" "*t
		end
	end
	s.what=strip(join(out,"\n"))
end

#---------------------------------------------------------------------------------------------------------------
# SVG figures
#---------------------------------------------------------------------------------------------------------------
Esc(s)=replace(string(s),"&"=>"&amp;","<"=>"&lt;",">"=>"&gt;","\""=>"&quot;")

#Viridis, 9 stops
const VIR=[(68,1,84),(71,44,122),(59,81,139),(44,113,142),(33,144,141),(39,173,129),(92,200,99),(170,220,50),(253,231,37)]
function Colour(t;shade=1.0)
	t=clamp(isnan(t) ? 0.0 : t,0,1)*(length(VIR)-1); i=min(floor(Int,t),length(VIR)-2); w=t-i
	c=[(1-w)*VIR[i+1][k]+w*VIR[i+2][k] for k=1:3].*shade
	return @sprintf("rgb(%d,%d,%d)",round.(Int,clamp.(c,0,255))...)
end

function NiceTicks(lo,hi;n=5)
	(isfinite(lo) && isfinite(hi)) || return Float64[]
	hi==lo && (hi=lo+1)
	raw=(hi-lo)/n; p=10.0^floor(log10(raw)); m=raw/p
	step=(m<1.5 ? 1 : m<3.5 ? 2 : m<7.5 ? 5 : 10)*p
	return collect(ceil(lo/step)*step:step:hi+step*1e-9)
end
function Fmt(v)
	v==0 && return "0"
	a=abs(v)
	(a>=1e4 || a<1e-3) ? @sprintf("%.3g",v) : @sprintf("%.4g",v)
end

function MeshSVG(P1,P2,P3,field,fieldname,view;W=440,H=330)
	n=size(P1,1)
	X=vcat(P1,P2,P3); c0=vec(mean(X,dims=1)); L=maximum(norm.(eachrow(X.-c0')))+eps()
	if view==:face
		F=eigen(Symmetric(cov(X))); nrm=F.vectors[:,1]
		up=abs(nrm[3])<0.9 ? [0,0,1.0] : [0,1.0,0]
	else
		az=deg2rad(-50); el=deg2rad(30)
		nrm=[cos(el)*cos(az),cos(el)*sin(az),sin(el)]       #towards the viewer
		up=[0,0,1.0]
	end
	u=normalize(cross(up,nrm)); v=normalize(cross(nrm,u))
	proj(p)=(dot(p-c0,u),dot(p-c0,v),dot(p-c0,nrm))
	tris=[(proj(P1[i,:]),proj(P2[i,:]),proj(P3[i,:])) for i=1:n]
	xs=[p[1] for t in tris for p in t]; ys=[p[2] for t in tris for p in t]
	cb=field===nothing ? 0 : 70
	sc=0.92*min((W-cb)/(maximum(xs)-minimum(xs)+eps()),H/(maximum(ys)-minimum(ys)+eps()))
	mx=(maximum(xs)+minimum(xs))/2; my=(maximum(ys)+minimum(ys))/2
	px(p)=((W-cb)/2+(p[1]-mx)*sc, H/2-(p[2]-my)*sc)
	order=sortperm([t[1][3]+t[2][3]+t[3][3] for t in tris])          #far first
	light=normalize([0.3,0.5,1.0])
	if field!==nothing
		f=field; lo,hi=extrema(filter(isfinite,f)); hi==lo && (hi=lo+1)
	end
	io=IOBuffer()
	print(io,"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 $W $H' width='$W' height='$H'>")
	for i in order
		t=tris[i]; a=collect(t[1]); b=collect(t[2]); c=collect(t[3])
		nn=cross(b-a,c-a); s=norm(nn)>0 ? abs(dot(nn/norm(nn),light)) : 1.0
		shade=0.55+0.45*s
		col=field===nothing ? (g=round(Int,120+110*shade); "rgb($g,$(g),$(min(255,g+20)))") : Colour((f[i]-lo)/(hi-lo);shade=0.75+0.25*shade)
		pts=join([@sprintf("%.1f,%.1f",px(p)...) for p in t]," ")
		print(io,"<polygon points='$pts' fill='$col' stroke='#333' stroke-width='0.35' stroke-opacity='0.7'/>")
	end
	#axes: x, y, z as seen in this view
	for (e,lab) in (([1.0,0,0],"x"),([0,1.0,0],"y"),([0,0,1.0],"z"))
		ex,ey=dot(e,u),dot(e,v)
		hypot(ex,ey)<0.05 && continue
		x1=24+20ex; y1=H-24-20ey
		print(io,@sprintf("<line x1='24' y1='%d' x2='%.1f' y2='%.1f' stroke='#555' stroke-width='1.2'/><text x='%.1f' y='%.1f' font-size='10' fill='#555' text-anchor='middle'>%s</text>",H-24,x1,y1,24+28ex,H-24-28ey+3.5,lab))
	end
	if field!==nothing
		x0=W-cb+18; y0=30; h=H-60
		for k=0:49
			print(io,@sprintf("<rect x='%d' y='%.1f' width='14' height='%.2f' fill='%s'/>",x0,y0+h*(1-(k+1)/50),h/50+0.5,Colour((k+0.5)/50)))
		end
		print(io,"<rect x='$x0' y='$y0' width='14' height='$h' fill='none' stroke='#555' stroke-width='0.6'/>")
		print(io,"<text x='$(x0+7)' y='$(y0-10)' font-size='11' text-anchor='middle'>$(Esc(fieldname))</text>")
		for (val,yy) in ((hi,y0),(lo,y0+h),((lo+hi)/2,y0+h/2))
			print(io,@sprintf("<text x='%d' y='%.1f' font-size='10'>%s</text>",x0+18,yy+3.5,Esc(Fmt(val))))
		end
	end
	print(io,"</svg>")
	return String(take!(io))
end

function PlotSVG(series,xlabel,ylabel;W=440,H=300,oneone=false)
	ml,mr,mt,mb=62,14,14,44
	xa=reduce(vcat,[filter(isfinite,s.x) for s in series]); ya=reduce(vcat,[filter(isfinite,s.y) for s in series])
	(isempty(xa) || isempty(ya)) && return "<p>(no finite values to plot)</p>"
	xlo,xhi=extrema(xa); ylo,yhi=extrema(ya)
	if oneone; lo=min(xlo,ylo); hi=max(xhi,yhi); xlo=ylo=lo; xhi=yhi=hi; end
	xhi==xlo && (xhi+=abs(xhi)+1; xlo-=abs(xlo)+1); yhi==ylo && (yhi+=abs(yhi)+1; ylo-=abs(ylo)+1)
	dy=0.05*(yhi-ylo); ylo-=dy; yhi+=dy; dx=0.02*(xhi-xlo); xlo-=dx; xhi+=dx
	X(x)=ml+(x-xlo)/(xhi-xlo)*(W-ml-mr); Y(y)=H-mb-(y-ylo)/(yhi-ylo)*(H-mt-mb)
	io=IOBuffer()
	print(io,"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 $W $H' width='$W' height='$H' font-family='sans-serif'>")
	print(io,"<rect x='$ml' y='$mt' width='$(W-ml-mr)' height='$(H-mt-mb)' fill='white' stroke='#888'/>")
	for t in NiceTicks(xlo,xhi)
		print(io,@sprintf("<line x1='%.1f' y1='%d' x2='%.1f' y2='%d' stroke='#eee'/><text x='%.1f' y='%d' font-size='10' text-anchor='middle'>%s</text>",X(t),mt,X(t),H-mb,X(t),H-mb+14,Esc(Fmt(t))))
	end
	for t in NiceTicks(ylo,yhi)
		print(io,@sprintf("<line x1='%d' y1='%.1f' x2='%d' y2='%.1f' stroke='#eee'/><text x='%d' y='%.1f' font-size='10' text-anchor='end'>%s</text>",ml,Y(t),W-mr,Y(t),ml-4,Y(t)+3.5,Esc(Fmt(t))))
	end
	oneone && print(io,@sprintf("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='#999' stroke-dasharray='4,3'/>",X(xlo),Y(xlo),X(xhi),Y(xhi)))
	print(io,"<text x='$((ml+W-mr)/2)' y='$(H-8)' font-size='11' text-anchor='middle'>$(Esc(xlabel))</text>")
	print(io,"<text transform='translate(13,$((mt+H-mb)/2)) rotate(-90)' font-size='11' text-anchor='middle'>$(Esc(ylabel))</text>")
	for s in series
		ok=isfinite.(s.x).&isfinite.(s.y)
		if s.style==:line
			o=sortperm(s.x[ok]); xs=s.x[ok][o]; ys=s.y[ok][o]
			print(io,"<polyline fill='none' stroke='$(s.colour)' stroke-width='1.8' points='",join([@sprintf("%.1f,%.1f",X(a),Y(b)) for (a,b) in zip(xs,ys)]," "),"'/>")
		else
			idx=findall(ok); length(idx)>400 && (idx=idx[round.(Int,range(1,length(idx),length=400))])
			for i in idx
				print(io,@sprintf("<circle cx='%.1f' cy='%.1f' r='2.3' fill='none' stroke='%s' stroke-width='1.1'/>",X(s.x[i]),Y(s.y[i]),s.colour))
			end
		end
	end
	lw=maximum(length(s.name) for s in series)*6.2+40
	print(io,"<rect x='$(ml+3)' y='$(mt+4)' width='$lw' height='$(14*length(series)+6)' fill='white' fill-opacity='0.85' stroke='#ccc'/>")
	for (k,s) in enumerate(series)
		yy=mt+14*k
		s.style==:line ? print(io,"<line x1='$(ml+8)' y1='$yy' x2='$(ml+26)' y2='$yy' stroke='$(s.colour)' stroke-width='1.8'/>") :
		                 print(io,"<circle cx='$(ml+17)' cy='$yy' r='2.6' fill='none' stroke='$(s.colour)' stroke-width='1.2'/>")
		print(io,"<text x='$(ml+31)' y='$(yy+4)' font-size='11'>$(Esc(s.name))</text>")
	end
	print(io,"</svg>")
	return String(take!(io))
end

#---------------------------------------------------------------------------------------------------------------
# The page
#---------------------------------------------------------------------------------------------------------------
const CSS="""
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:1120px;margin:0 auto;padding:24px;color:#222;line-height:1.45}
h1{margin-bottom:4px} .meta{color:#666;font-size:14px;margin-bottom:22px}
table{border-collapse:collapse;font-size:14px} td,th{padding:5px 10px;white-space:normal;border-bottom:1px solid #e3e3e3;text-align:left;vertical-align:top}
th{background:#f6f6f6} td:last-child{white-space:nowrap} .pass{color:#1a7f37;font-weight:600} .fail{color:#cf222e;font-weight:600} .skip{color:#777;font-weight:600}
section{border:1px solid #ddd;border-radius:8px;padding:16px 20px;margin:22px 0}
section.failed{border-color:#cf222e}
section h2{margin:0 0 4px 0;font-size:20px} .file{font-family:monospace;font-size:13px;color:#555}
.figs{display:flex;flex-wrap:wrap;gap:14px;margin:10px 0} figure{margin:0} figcaption{font-size:13px;color:#444;max-width:440px}
figure.wide img{max-width:100%;border:1px solid #eee} figure.wide{width:100%} figure.wide figcaption{max-width:none}
.err{background:#fff0f0;border:1px solid #f3b6b6;padding:8px;white-space:pre-wrap;font-family:monospace;font-size:12px;max-height:260px;overflow:auto}
.note{color:#444;font-size:14px} ul{margin:4px 0} .what{white-space:pre-line}
"""

Status(s)=s.nfail>0 ? ("FAILED","fail") : s.skipped ? ("skipped","skip") : ("passed","pass")

function Section(io,s,k)
	ok=s.nfail==0
	repo=get(ENV,"GITHUB_REPOSITORY",""); sha=get(ENV,"GITHUB_SHA","")
	src=isempty(repo) ? Esc(s.file) : "<a href='https://github.com/$repo/blob/$sha/test/$(s.file)'>$(Esc(s.file))</a>"
	print(io,"<section id='t$k' class='$(ok ? "" : "failed")'><h2>$(Esc(isempty(s.title) ? s.file : s.title))</h2>")
	checks=s.skipped ? "no checks ran: this test needs a package that is not loaded here (BuildCGAL or CutAndDisplaceJuliaPlots), so it was skipped" :
	       s.npass+s.nfail==0 ? "no @test checks: passes if the script runs without error" : "$(s.npass) checks passed"*(s.nfail>0 ? ", $(s.nfail) failed" : "")
	print(io,"<div class='file'>$src · <span class='$(Status(s)[2])'>$(uppercase(Status(s)[1]))</span> · $checks",@sprintf(" · %.1f s",s.time),"</div>")
	isempty(s.what) || print(io,"<p class='what'>$(Esc(s.what))</p>")
	isempty(s.reference) || print(io,"<p><b>Compared with:</b> $(Esc(s.reference))</p>")
	isempty(s.setup) || print(io,"<b>Set-up</b><ul>",join(["<li>$(Esc(l))</li>" for l in s.setup]),"</ul>")
	figs=String[]; rows=String[]; notes=String[]
	for it in s.items
		if it[1]==:image
			push!(figs,"<figure class='wide'><a href='figures/$(basename(it[2]))'><img src='figures/$(basename(it[2]))' alt='figure'></a><figcaption>$(isempty(s.figtext) ? "Figure saved by the test" : Esc(s.figtext)) (click to enlarge)</figcaption></figure>")
		elseif it[1]==:mesh
			(_,label,P1,P2,P3,f,fname,view)=it
			push!(figs,"<figure>"*MeshSVG(P1,P2,P3,f,fname,view)*"<figcaption>$(Esc(label)) ($(size(P1,1)) triangles)</figcaption></figure>")
		elseif it[1]==:compare
			(_,name,c,a,x,xl,yl,tol,plot)=it
			ok=isfinite.(c).&isfinite.(a)
			err=maximum(abs.(c[ok].-a[ok]);init=0.0); ref=maximum(abs.(a[ok]);init=0.0)
			pct=ref>0 ? 100*err/ref : NaN
			if x===nothing
				svg=PlotSVG([(x=a,y=c,name="computed vs analytical",style=:points,colour="#d1495b")],
				            isempty(xl) ? "analytical" : xl, isempty(yl) ? "computed" : yl; oneone=true)
			else
				svg=PlotSVG([(x=x,y=a,name="analytical",style=:line,colour="#222"),(x=x,y=c,name="computed",style=:points,colour="#d1495b")],xl,yl)
			end
			plot && push!(figs,"<figure>$svg<figcaption>$(Esc(name))</figcaption></figure>")
			push!(rows,"<tr><td>$(Esc(name))</td><td>max |error| $(Esc(Fmt(err)))</td><td>$(isnan(pct) ? "" : @sprintf("%.3g%% of max |analytical|",pct))</td><td>$(Esc(tol))</td></tr>")
		elseif it[1]==:value
			(_,name,c,e,tol)=it
			fv(v)=v isa Real ? Fmt(v) : Esc(string(v))
			push!(rows,"<tr><td>$(Esc(name))</td><td>$(fv(c))</td><td>$(e===nothing ? "" : "expected "*fv(e))</td><td>$(Esc(tol))</td></tr>")
		else
			push!(notes,"<p class='note'>$(Esc(it[2]))</p>")
		end
	end
	isempty(figs) || print(io,"<div class='figs'>",join(figs),"</div>")
	isempty(rows) || print(io,"<table><tr><th>Result</th><th>Value</th><th></th><th>Tolerance</th></tr>",join(rows),"</table>")
	print(io,join(notes))
	isempty(s.errors) || print(io,"<p class='fail'>Failures</p><div class='err'>",Esc(join(s.errors,"\n\n")),"</div>")
	print(io,"</section>")
end

function Page()
	io=IOBuffer()
	sha=get(ENV,"GITHUB_SHA",""); repo=get(ENV,"GITHUB_REPOSITORY","")
	commit=isempty(sha) ? "local run" : "commit <a href='https://github.com/$repo/commit/$sha'>$(sha[1:min(7,end)])</a>"
	np=count(s->s.nfail==0 && !s.skipped,Scripts); ns=count(s->s.skipped,Scripts); nf=count(s->s.nfail>0,Scripts)
	print(io,"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",
	      "<title>CutAndDisplaceJulia test report</title><style>$CSS</style></head><body>")
	print(io,"<h1>CutAndDisplaceJulia test report</h1><div class='meta'>$commit · ",Libc.strftime("%Y-%m-%d %H:%M",time()),(haskey(ENV,"GITHUB_SHA") ? " UTC" : "")," · Julia $(VERSION) · $(Sys.KERNEL) · ",
	      "<span class='$(nf==0 ? "pass" : "fail")'>$np of $(length(Scripts)) test scripts passed</span>$(nf>0 ? ", <span class='fail'>$nf failed</span>" : "")$(ns>0 ? ", $ns skipped" : "")</div>")
	print(io,"<table><tr><th>Test</th><th>Script</th><th>Result</th><th>Checks</th><th>Time</th></tr>")
	for (k,s) in enumerate(Scripts)
		ok=s.nfail==0
		print(io,"<tr><td><a href='#t$k'>$(Esc(isempty(s.title) ? s.file : s.title))</a></td><td class='file'>$(Esc(s.file))</td>",
		      "<td class='$(Status(s)[2])'>$(Status(s)[1])</td><td>$(s.npass+s.nfail==0 ? "–" : "$(s.npass)"*(s.nfail>0 ? " / $(s.nfail) failed" : ""))</td><td>",@sprintf("%.1f s",s.time),"</td></tr>")
	end
	print(io,"</table>")
	for (k,s) in enumerate(Scripts); Section(io,s,k); end
	print(io,"</body></html>")
	return String(take!(io))
end

#Markdown table for the GitHub Actions job summary
function Summary()
	io=IOBuffer()
	repo=get(ENV,"GITHUB_REPOSITORY","")
	np=count(s->s.nfail==0 && !s.skipped,Scripts); ns=count(s->s.skipped,Scripts); nf=count(s->s.nfail>0,Scripts)
	print(io,"### Test report: $np of $(length(Scripts)) test scripts passed",nf>0 ? ", $nf failed" : "",ns>0 ? ", $ns skipped" : "","\n\n")
	isempty(repo) || print(io,"Full report with figures: https://$(lowercase(split(repo,"/")[1])).github.io/$(split(repo,"/")[2])/\n\n")
	print(io,"| Test | Script | Result | Checks | Time |\n|---|---|---|---|---|\n")
	for s in Scripts
		print(io,"| ",replace(isempty(s.title) ? s.file : s.title,"|"=>"/")," | `",s.file,"` | ",s.nfail>0 ? "❌ FAILED" : s.skipped ? "⏭ skipped" : "✅ passed"," | ",
		      s.npass+s.nfail==0 ? "–" : "$(s.npass)"*(s.nfail>0 ? " / $(s.nfail) failed" : "")," | ",@sprintf("%.1f s",s.time)," |\n")
	end
	return String(take!(io))
end

function JUnit()
	io=IOBuffer()
	nt=sum(s->max(s.npass+s.nfail,1),Scripts;init=0); nf=sum(s->s.nfail,Scripts;init=0)
	print(io,"<?xml version='1.0' encoding='UTF-8'?>\n<testsuites tests='$nt' failures='$nf'>\n<testsuite name='CutAndDisplaceJulia' tests='$nt' failures='$nf'>\n")
	for s in Scripts
		print(io,@sprintf("<testcase classname='%s' name='%s' time='%.2f'>",Esc(s.file),Esc(isempty(s.title) ? s.file : s.title),s.time))
		s.nfail>0 && print(io,"<failure message='$(s.nfail) failed'>",Esc(join(s.errors,"\n\n")),"</failure>")
		print(io,"</testcase>\n")
	end
	print(io,"</testsuite>\n</testsuites>\n")
	return String(take!(io))
end

end
