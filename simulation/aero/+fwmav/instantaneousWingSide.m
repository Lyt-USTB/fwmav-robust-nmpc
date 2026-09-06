function [wSide,diagnostic] = instantaneousWingSide(t,grid,op,model,side)
%INSTANTANEOUSWINGSIDE Blade-element evaluation of one wing side.
% Evaluate one mirrored wing side. The body frame is x_B right, y_B
% forward, z_B up; side=-1 is left and side=+1 is right.

assert(side==-1 || side==1,'side must be -1 or +1.');
Ne = grid.Ne;
r = grid.r;
c = grid.c;
dA = grid.dA;

if side<0
    f = op.ua(1);
    phase0 = op.phase0(1);
else
    f = op.ua(2);
    phase0 = op.phase0(2);
end
deltaP = op.ua(3);
deltaY = op.ua(4);

% Independent motor phase and passive periodic twist reconstruction.
chi = 2*pi*f*t+phase0;
phi = model.strokeAmplitude*cos(chi);
phiDot = -model.strokeAmplitude*2*pi*f*sin(chi);
beta = pi/2+model.pitchExcursion*sin(chi);
betaDot = model.pitchExcursion*2*pi*f*cos(chi);

% Positive pitch-servo dihedral and positive yaw-servo antisymmetric root
% rotation follow the command convention used in the paper.
gammaRoot = deltaP-side*deltaY;
Rroot = fwmav.rotationX(gammaRoot);

er0 = repmat([side*cos(phi), sin(phi), 0],Ne,1);
et0 = repmat([-side*sin(phi), cos(phi), 0],Ne,1);
ez0 = repmat([0 0 1],Ne,1);
er = er0*Rroot';
et = et0*Rroot';
ez = ez0*Rroot';
ec = cos(beta)*et + sin(beta)*ez;
en = -sin(beta)*et + cos(beta)*ez;

 % The membrane is mounted below the leading-edge beam, so the chord
 % points downward.
 p = repmat(model.rootPosition(:)',Ne,1) ...
     +bsxfun(@times,r,er)+bsxfun(@times,-0.25*c,ec);

% vLocal is the element velocity relative to still air. The relative
% airflow seen by the element is therefore U=-vLocal. The body-rate term
% uses omega x p with p measured from the center of mass.
vWing = bsxfun(@times,r*phiDot,et);
omegaMat = repmat(op.omegaB(:)',Ne,1);
vBodyMat = repmat(op.vB(:)',Ne,1);
vLocal = vBodyMat + cross(omegaMat,p,2) + vWing;
U = -vLocal;

% Remove spanwise flow and define the oriented angle in the chord-normal
% plane. atan2 retains the sign and quadrant that acos would discard.
Uspan = sum(U.*er,2);
U2 = U-bsxfun(@times,Uspan,er);
speed = sqrt(sum(U2.^2,2));
uChord = sum(U2.*ec,2);
uNormal = sum(U2.*en,2);
alphaSigned = atan2(uNormal,uChord);
alphaEffective = atan2(abs(uNormal),abs(uChord));

% The normal coefficient retains the oriented incidence through sin(alpha).
% The tangential resistance follows the signed chordwise projection. Thus,
% both components oppose their corresponding element-velocity components.
CNSigned = 3.4*sin(alphaSigned);
CT = zeros(Ne,1);
mask = alphaEffective<=pi/4;
CT(mask) = 0.4*cos(2*alphaEffective(mask)).^2;
chordSense = zeros(Ne,1);
chordSense(uChord>1e-12) = 1;
chordSense(uChord<-1e-12) = -1;

q = 0.5*model.rho*dA.*speed.^2;
FN = bsxfun(@times,q.*CNSigned,en);
FT = bsxfun(@times,q.*CT.*chordSense,ec);

% Rotational circulation retains the signed passive twist rate.
qRot = 0.5*model.rho*dA.*c*model.Cr.*betaDot.*speed;
FRot = bsxfun(@times,qRot,en);

dF = FN+FT+FRot;
dTau = cross(p,dF,2);
wSide = [sum(dF,1)';sum(dTau,1)'];

if nargout>1
    diagnostic.side = side;
    diagnostic.chi = chi;
    diagnostic.phi = phi;
    diagnostic.phiDot = phiDot;
    diagnostic.beta = beta;
    diagnostic.betaDot = betaDot;
    diagnostic.basisParity = side*sum(cross(er,ec,2).*en,2);
    diagnostic.speed = speed;
    diagnostic.uChord = uChord;
    diagnostic.uNormal = uNormal;
    diagnostic.alphaSigned = alphaSigned;
    diagnostic.alphaEffective = alphaEffective;
    diagnostic.er = er;
    diagnostic.ec = ec;
    diagnostic.en = en;
    diagnostic.position = p;
    diagnostic.elementVelocity = vLocal;
    diagnostic.relativeFlow = U;
    diagnostic.projectedRelativeFlow = U2;
    diagnostic.normalForce = FN;
    diagnostic.chordwiseForce = FT;
    diagnostic.rotationalForce = FRot;
    diagnostic.elementForce = dF;
    diagnostic.elementMoment = dTau;
end
end
