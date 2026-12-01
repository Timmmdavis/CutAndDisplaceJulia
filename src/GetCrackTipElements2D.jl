function GetCrackTipElements2D(P1,P2)
# GetCrackTipElements2D: Flags the end (tip) elements of 2D lines: elements with a point not shared
#                   with any other element. Port of GetCrackTipElements2d.m.
#
# usage:
# EndElsLoc=GetCrackTipElements2D(P1,P2)
#
# Arguments: (output)
# EndElsLoc         - 0: not a tip element; 1: its P1 is the free tip; 2: its P2 is the free tip;
#                     3: both (a single-element line).
#
#  Author: Tim Davis (MATLAB original), Julia port 2026

S1=Set(Tuple.(eachrow(P1)))                                        # all start points
S2=Set(Tuple.(eachrow(P2)))                                        # all end points
EndElsP1=[!(Tuple(P1[i,:]) in S2) for i in axes(P1,1)]             # start point is nobody's end point
EndElsP2=[!(Tuple(P2[i,:]) in S1) for i in axes(P2,1)]             # end point is nobody's start point
EndElsLoc=EndElsP1.*1 .+ EndElsP2.*2                               # flag as in MATLAB
if length(S1)!=size(P1,1) || length(S2)!=size(P2,1)                # two elements sharing a start/end point
	error("P1 or P2 has two elements with the same point (check the normals)")
end
return EndElsLoc
end
