function c = chordDistribution(r,model)
%CHORDDISTRIBUTION Chord length along the span, interpolated from the profile.

xi = r/model.halfSpan;
c = model.chordScale*pchip(model.chordXi,model.chordRaw,xi);
c = max(c,1e-5);
end
