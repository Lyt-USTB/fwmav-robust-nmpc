function model = makeNimblePlusModel()
%MAKENIMBLEPLUSMODEL Geometry, mass and kinematic parameters of the vehicle.

model.rho = 1.225;
model.g = 9.81;
model.mass = 0.1026;
model.wingspan = 0.490;
model.halfSpan = model.wingspan/2;

% The published value A_w=247.1 cm^2 is interpreted as the total vehicle
% planform area; one independently driven side uses half that value.
model.areaTotal = 247.1e-4;
model.areaPerSide = model.areaTotal/2;

% Wing-root reference relative to the CoM. The approximately 60-mm
% vertical offset is retained, with no additional fore-aft or lateral
% offset in this equivalent interface.
model.rootPosition = [0;0;0.060];

% Nominal command-based wing reconstruction. The periodic wing pitch is
% a passive/kinematic reconstruction and is independent of the two servo
% commands. The servos act through root/stroke-plane geometry below.
model.strokeAmplitude = deg2rad(55);

% Symmetric passive-pitch reconstruction. The mid-stroke effective angle
% of attack is 54 deg. The geometric chord angle therefore crosses 90 deg
% at each stroke reversal and reaches alpha and pi-alpha in the two half
% strokes. This preserves the required half-stroke parity without treating
% beta as a servo command or as a measured in-flight quantity.
model.midstrokeAoA = deg2rad(54);
model.pitchExcursion = pi/2-model.midstrokeAoA;

model.x0hat = 0.25;
model.Cr = 2*pi*(0.75-model.x0hat);
model.aeroScale = 1.0;

% Smooth equivalent chord samples. They are rescaled so that
% integral_0^L c(r)dr equals areaPerSide and are held fixed between N_e
% levels.
model.chordXi = [0 .08 .20 .38 .58 .76 .90 .97 1.00];
model.chordRaw = [0.025 0.055 0.095 0.125 0.132 ...
                  0.112 0.070 0.025 0.004];
rq = linspace(0,model.halfSpan,20001);
cq = pchip(model.chordXi,model.chordRaw,rq/model.halfSpan);
rawArea = trapz(rq,cq);
model.chordScale = model.areaPerSide/rawArea;

model.forceScale = model.mass*model.g;
model.momentScale = model.forceScale*model.halfSpan;
model.wrenchScale = [model.forceScale*ones(3,1); ...
                     model.momentScale*ones(3,1)];

% Public single-side thrust data. Total vehicle thrust is twice this.
model.bench.motorCommand = [10000 13500 17000 20500 24000 ...
                            27500 31000 34500 38000 41500]';
model.bench.frequency_Hz = [1.53 4.33 6.21 7.85 9.60 ...
                            11.19 12.69 14.42 15.98 17.48]';
model.bench.singleSide_gf = [0.59 5.84 13.29 22.92 32.62 ...
                             43.33 53.85 64.02 75.22 81.49]';
end
