function wB = instantaneousBEM(t,grid,op,model,applyScale)
%INSTANTANEOUSBEM Blade-element force and moment at one instant of the stroke.
% Instantaneous quasi-steady BEM for two independently driven equivalent
% wing pairs. The wing angles are command/phase/geometry reconstructions,
% not direct in-flight measurements.

wB = fwmav.instantaneousWingSide(t,grid,op,model,-1) ...
   + fwmav.instantaneousWingSide(t,grid,op,model,+1);
if applyScale
    wB = model.aeroScale*wB;
end
end
