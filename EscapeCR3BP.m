%%% EscapeCR3BP.jl
%%% Jonathan LeFevre Richmond
%%% C: 16 June 2026
%%% U: 10 November 2026

clear

%% Import Map Data
mapsData = load('../PhDScripts/Output/ApseMaps/CR3BP_1_peri_pro_500_3.0663.mat');
mapFields = fieldnames(mapsData);
map = mapsData.(mapFields{1});
primary = map.primary;
switch map.grade
    case "pro"
        grade = "prograde";
    case "retro"
        grade = "retrograde";
end
switch map.apse
    case "peri"
        apse = "periapsis";
    case "apo"
        apse = "apoapsis";
end
JC = map.JC;
disp(primary+"-centered "+grade+" "+apse+" map: JC = "+JC)

n = length(map.flags);
xGrid = map.q(1,:);
yGrid = map.q(2,:);
flags = map.flags;
periapses = map.periapses;
periapsesIndices = map.periapsesIndices;

%% Earth-Moon Data
gmE = 3.9860043543609593E5; % Earth gravitational parameter [km^3/s^2]
mE = gmE/6.67384E-20; % Earth mass [kg]
RE = 6.371008366666666E3; % Earth radius [km]

gmm = 4.9028000661637961E3; % Moon gravitational parameter [km^3/s^2]
mm = gmm/6.67384E-20; % Moon mass [kg]
Rm = 1.7374000000000003E3; % Moon radius [km]

muEM = gmm/(gmE+gmm); % Mass ratio
mstarEM = (gmE+gmm)/6.67384E-20; % Characteristic mass [kg]
lstarEM = 3.8474799201129237E5; % Characteristic length [km]
tstarEM = sqrt(lstarEM^3/(gmE+gmm)); % Characteristic time [s]

g1EM = muEM; % Initial guess
delg1 = 1;
while abs(delg1) > eps
    f = ((1-muEM)/((1-g1EM)^2))-(muEM/(g1EM^2))-1+muEM+g1EM;
    fprime = ((2*(1-muEM))/((1-g1EM)^3))+((2*muEM)/(g1EM^3))+1;
    g1EMnew = g1EM-(f/fprime);
    delg1 = g1EMnew-g1EM;
    g1EM = g1EMnew;
    i = i+1;
end
a1EM = 1-muEM-g1EM;

g2EM = muEM; % Initial guess
delg2 = 1;
while abs(delg2) > eps
    f = ((1-muEM)/((1+g2EM)^2))+(muEM/(g2EM^2))-1+muEM-g2EM;
    fprime = ((-2*(1-muEM))/((1+g2EM)^3))-((2*muEM)/(g2EM^3))-1;
    g2EMnew = g2EM-(f/fprime);
    delg2 = g2EMnew-g2EM;
    g2EM = g2EMnew;
    i = i+1;
end
a2EM = 1-muEM+g2EM;

g3EM = muEM; %Initial guess
delg3 = 1;
while abs(delg3) > eps
    f = ((1-muEM)/(g3EM^2))+(muEM/((1+g3EM)^2))-muEM-g3EM;
    fprime = ((-2*(1-muEM))/(g3EM^3))-((2*muEM)/((1+g3EM)^3))-1;
    g3EMnew = g3EM-(f/fprime);
    delg3 = g3EMnew-g3EM;
    g3EM = g3EMnew;
    i = i+1;
end
a3EM = -1*muEM-g3EM;

a45EM = 0.5-muEM;
b4EM = sqrt(3)/2;
b5EM = -b4EM;

%% Sun-Earth Data
gmS = 1.327124400419393E11; % Sun gravitational parameter [km^3/s^2]
mS = gmS/6.67384E-20; % Sun mass [kg]
RS = 6.96E5; % Sun radius [km]

muSE = gmE/(gmS+gmE); % Mass ratio
mstarSE = (gmS+gmE)/6.67384E-20; % Characteristic mass [kg]
lstarSE = 1.4959789217545033E8; % Characteristic length [km]
tstarSE = sqrt(lstarSE^3/(gmS+gmE)); % Characteristic time [s]

g1SE = muSE; % Initial guess
delg1 = 1;
while abs(delg1) > eps
    f = ((1-muSE)/((1-g1SE)^2))-(muSE/(g1SE^2))-1+muSE+g1SE;
    fprime = ((2*(1-muSE))/((1-g1SE)^3))+((2*muSE)/(g1SE^3))+1;
    g1SEnew = g1SE-(f/fprime);
    delg1 = g1SEnew-g1SE;
    g1SE = g1SEnew;
    i = i+1;
end
a1SE = 1-muSE-g1SE;

g2SE = muSE; % Initial guess
delg2 = 1;
while abs(delg2) > eps
    f = ((1-muSE)/((1+g2SE)^2))+(muSE/(g2SE^2))-1+muSE-g2SE;
    fprime = ((-2*(1-muSE))/((1+g2SE)^3))-((2*muSE)/(g2SE^3))-1;
    g2SEnew = g2SE-(f/fprime);
    delg2 = g2SEnew-g2SE;
    g2SE = g2SEnew;
    i = i+1;
end
a2SE = 1-muSE+g2SE;

g3SE = muSE; %Initial guess
delg3 = 1;
while abs(delg3) > eps
    f = ((1-muSE)/(g3SE^2))+(muSE/((1+g3SE)^2))-muSE-g3SE;
    fprime = ((-2*(1-muSE))/(g3SE^3))-((2*muSE)/((1+g3SE)^3))-1;
    g3SEnew = g3SE-(f/fprime);
    delg3 = g3SEnew-g3SE;
    g3SE = g3SEnew;
    i = i+1;
end
a3SE = -1*muSE-g3SE;

a45SE = 0.5-muSE;
b4SE = sqrt(3)/2;
b5SE = -b4SE;

RSoIE = 0.09877*lstarSE; % Earth sphere of influence radius [km]
rHill = 3.8897077389538994; % Earth Hill sphere radius

%% Sun-Mars Data
gmM = 4.282837362069909E4; % Mars gravitational parameter [km^3/s^2]
mM = gmM/6.67384E-20; % Mars mass [kg]
RM = 3.3895266666666666E3; % Mars radius [km]

muSM = gmM/(gmS+gmM); % Mass ratio
mstarSM = (gmS+gmM)/6.67384E-20; % Characteristic mass [kg]
lstarSM = 2.2794082723873448E8; % Characteristic length [km]
tstarSM = sqrt(lstarSM^3/(gmS+gmM)); % Characteristic time [s]

g1SM = muSM; % Initial guess
delg1 = 1;
while abs(delg1) > eps
    f = ((1-muSM)/((1-g1SM)^2))-(muSM/(g1SM^2))-1+muSM+g1SM;
    fprime = ((2*(1-muSM))/((1-g1SM)^3))+((2*muSM)/(g1SM^3))+1;
    g1SMnew = g1SM-(f/fprime);
    delg1 = g1SMnew-g1SM;
    g1SM = g1SMnew;
    i = i+1;
end
a1SM = 1-muSM-g1SM;

g2SM = muSM; % Initial guess
delg2 = 1;
while abs(delg2) > eps
    f = ((1-muSM)/((1+g2SM)^2))+(muSM/(g2SM^2))-1+muSM-g2SM;
    fprime = ((-2*(1-muSM))/((1+g2SM)^3))-((2*muSM)/(g2SM^3))-1;
    g2SMnew = g2SM-(f/fprime);
    delg2 = g2SMnew-g2SM;
    g2SM = g2SMnew;
    i = i+1;
end
a2SM = 1-muSM+g2SM;

g3SM = muSM; %Initial guess
delg3 = 1;
while abs(delg3) > eps
    f = ((1-muSM)/(g3SM^2))+(muSM/((1+g3SM)^2))-muSM-g3SM;
    fprime = ((-2*(1-muSM))/(g3SM^3))-((2*muSM)/((1+g3SM)^3))-1;
    g3SMnew = g3SM-(f/fprime);
    delg3 = g3SMnew-g3SM;
    g3SM = g3SMnew;
    i = i+1;
end
a3SM = -1*muSM-g3SM;

a45SM = 0.5-muSM;
b4SM = sqrt(3)/2;
b5SM = -b4SM;

%% Colormap
colorMap = viridis(6); % Escape
colorMap(7,:) = [0.78, 0.72, 0.66]; % Capture
colorMap(8,:) = [1, 0, 0]; % Impact
% colorMap(8,:) = [0.78, 0.72, 0.66]; % Impact
colorMap(9,:) = [0, 0, 0]; % Invalid apse
colorMap(10,:) = [1, 1, 1]; % ZVC
% colorMap(10,:) = [0, 0, 0]; % ZVC
% colorMap(9,:) = [1, 1, 1]; % Invalid apse

%% Import Apse Data
% apseData = load('../PhDScripts/Output/ApseStatesCR3BP.mat');
% qOrbit = apseData.qOrbit;
% tOrbit = apseData.orbitP;
% initialStates = apseData.initialStates;
% periStates = apseData.periStates;
% periTimes = apseData.periTimes;
% periProgrades = apseData.periProgrades;
% if grade == "prograde"
%     mask = periProgrades;
% else
%     mask = ~periProgrades;
% end
% xPeri = periStates(1,mask)';
% yPeri = periStates(2,mask)';
% 
% trajEscE = apseData.escE;
% trajEscv = apseData.escv;
% trajq0 = apseData.q0;
% trajt1 = apseData.t1;
% trajDeltav1 = apseData.Deltav1;
% trajq1 = apseData.q1;
% trajt2 = apseData.t2;
% trajDeltav2 = apseData.Deltav2;
% trajq2 = apseData.q2;
% trajNewJC = apseData.newJC;
% trajNewEscE = apseData.newEscE;
% trajNewEscv = apseData.newEscv;
% trajPeriStates = apseData.peris;
% trajApoStates = apseData.apos;
% 
% % xTrajSample = 0.954778;
% % yTrajSample = -0.0223341;
% % trajIdx = find((abs(periStates(1,:)-xTrajSample) < 1E-5) & (abs(periStates(2,:)-yTrajSample) < 1E-5))
% % Perigee
% % trajIdx = 63 % Indirect
% % trajIdx = 75 % Capture (abstract)
% % trajIdx = 99 % Capture
% % trajIdx = 22 % Capture with option for high-energy maneuver
% % Perilune
% % trajIdx = 141 % Capture

%% Import Manifold Data
% manifoldData = load('../PhDScripts/Output/ManifoldLobesCR3BP.mat');
% initialStates = manifoldData.initialStates;
% apoStates = manifoldData.periStates;
% apoIndices = manifoldData.periIndices;
% periStates = manifoldData.apoStates;
% periIndices = manifoldData.apoIndices;
% 
% proMask = false(1,size(periStates, 2));
% for j = 1:length(proMask)
%     h = cross(periStates(1:3,j), periStates(4:6,j));
%     d = norm(periStates(1:2,j));
%     proMask(j) = (h(3) > 0) && (d < 1);
% end
% [uniqueID, firstIdx] = unique(periIndices(proMask), 'stable');
% validInitialStates = initialStates(:,uniqueID);

%% Map
% fig1 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xGrid, yGrid, 1.75, colorMap(flags+1,:), 'filled', 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter(nan, nan, 20, colorMap(7,:), 'filled', 'DisplayName', "Capture")
% scatter(nan, nan, 20, colorMap(8,:), 'filled', 'DisplayName', "Impact")
% scatter(nan, nan, 20, colorMap(10,:), 'filled', 'DisplayName', "ZVC")
% % scatter(xPeri, yPeri, 30, 'm', 'filled', 'DisplayName', "Manifold")
% % scatter(xPeri(63), yPeri(63), 50, 'g', 'filled', 'DisplayName', "Sample 1")
% % scatter(xPeri(75), yPeri(75), 50, 'c', 'filled', 'DisplayName', "Sample 2")
% % scatter(periStates(1,trajIdx), periStates(2,trajIdx), 50, 'g', 'filled', 'DisplayName', "Sample")
% % scatter(sol1.y(1,1), sol1.y(2,1), 50, 'c', 'filled', 'DisplayName', "Selected Peri.")
% % scatter(sol2.y(1,1), sol2.y(2,1), 50, 'c', 'filled', 'DisplayName', "Selected Peri.")
% % scatter3(trajPeriStates(1,:), trajPeriStates(2,:), trajPeriStates(3,:), 50, 'c', 'o', 'filled', 'HandleVisibility', 'off')
% % scatter(periStates(1,proMask), periStates(2,proMask), 10, 'c', 'filled', 'DisplayName', "Stable Manifold")
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.: JC = "+JC, 'Interpreter', 'latex')
% colormap(colorMap(1:6,:))
% cb1 = colorbar;
% clim([-0.5 5.5])
% cb1.Ticks = 0:5;
% cb1.TickLabels = [string(0:4), "5+"];
% ylabel(cb1, "Periapses", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% % ylabel(cb1, "Apoapses", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb1.Label.Position = cb1.Label.Position+[-2.3 3.1 0];
% leg1 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg1.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax1 = gca;
% ax1.SortMethod = 'childorder';
% % exportgraphics(fig1, 'EscapeCR3BP_1.png', 'BackgroundColor', 'k')
% % exportgraphics(fig1, 'EscapeCR3BP_1.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% Propagators
odeCR3BPEM = @(t,r) ODE_CR3BP(t, r, muEM);
odeOpts = odeset('RelTol', 1E-12, 'AbsTol', 1E-12);

%% Manifold Figure
% xSample = -0.0168337;
% ySample = 0.416032;
% idx = find((abs(xGrid-xSample) < 1E-5) & (abs(yGrid-ySample) < 1E-5));
% qSample = map.q(:,idx);
% solSample = ode89(odeCR3BPEM, [0 2*pi], qSample, odeOpts);
% 
% fig23 = figure("Position", [200 100 1200 750]);
% hold on
% for j = 1:2:size(initialStates, 2)
%     q = initialStates(:,j);
%     sol = ode89(odeCR3BPEM, [0 -3*pi], q, odeOpts);
%     h = cross(sol.y(1:3,end), sol.y(4:6,end));
%     if h(3) > 0
%         plot(sol.y(1,:), sol.y(2,:), 'Color', 0.7*[1 1 1], 'LineWidth', 1, 'HandleVisibility', 'off')
%     end
% end
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% L1 = scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$");
% L2 = scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$");
% p231 = plot(nan, nan, 'Color', 0.7*[1 1 1], 'LineWidth', 1, 'DisplayName', "Stable Manifold");
% p232 = plot3WithArrows(solSample.y(1,:), solSample.y(2,:), solSample.y(3,:), 'NumArrows', 3);
% set(p232, 'DisplayName', "Sample Escape Traj.")
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg23 = legend([Earth, Moon, L1, L2, p231, p232], 'Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg23.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax23 = gca;
% ax23.SortMethod = 'childorder';
% % exportgraphics(fig23, 'EscapeCR3BP_23.png','BackgroundColor', 'w')

%% Import Assist Data
% assistOrbitData = load('../PhDScripts/Output/AssistOrbitEscapeCR3BP.mat');
% orbitIC = assistOrbitData.orbitIC;
% orbitP = assistOrbitData.orbitP;
% qOrbits = assistOrbitData.orbitStates;
% qMans = assistOrbitData.manifoldStates;
% t0s = assistOrbitData.initialTimes;
% q0s = assistOrbitData.initialStates;
% 
% qPeri0 = assistOrbitData.qPeri0;
% tPeri0 = assistOrbitData.tPeri0;
% Deltav1 = assistOrbitData.Deltav1;
% qPeri1 = assistOrbitData.qPeri1;
% tPeri1 = assistOrbitData.tPeri1;
% JC1 = assistOrbitData.JC1;
% Deltav2 = assistOrbitData.Deltav2;
% qPeri2 = assistOrbitData.qPeri2;
% tPeri2 = assistOrbitData.tPeri2;
% JC2 = assistOrbitData.JC2;
% Deltav3 = assistOrbitData.Deltav3;
% qPeri3 = assistOrbitData.qPeri3;
% tPeri3 = assistOrbitData.tPeri3;
% tEsc = assistOrbitData.tEsc;
% gamma = assistOrbitData.gamma;

%% Assist Escape Sample
% sampleIdx = 12;
% % 1: perigee 6 efficient
% % 2: perigee 4 efficient
% % 3: perigee 4 inefficient
% 
% solOrbit = ode89(odeCR3BPEM, [0 orbitP], orbitIC, odeOpts);
% 
% tInterp = [0:(0.05*3600*24/tstarEM):(t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3+tEsc), t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3+tEsc];
% tMan = [tInterp(tInterp < t0s(sampleIdx)), t0s(sampleIdx)];
% t0 = [t0s(sampleIdx), tInterp((tInterp > t0s(sampleIdx) & (tInterp < t0s(sampleIdx)+tPeri0))), t0s(sampleIdx)+tPeri0];
% t1 = [t0s(sampleIdx)+tPeri0, tInterp((tInterp > t0s(sampleIdx)+tPeri0) & (tInterp < t0s(sampleIdx)+tPeri0+tPeri1)), t0s(sampleIdx)+tPeri0+tPeri1];
% t2 = [t0s(sampleIdx)+tPeri0+tPeri1, tInterp((tInterp > t0s(sampleIdx)+tPeri0+tPeri1) & (tInterp < t0s(sampleIdx)+tPeri0+tPeri1+tPeri2)), t0s(sampleIdx)+tPeri0+tPeri1+tPeri2];
% t3 = [t0s(sampleIdx)+tPeri0+tPeri1+tPeri2, tInterp((tInterp > t0s(sampleIdx)+tPeri0+tPeri1+tPeri2) & (tInterp < t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3)), t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3];
% t4 = [t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3, tInterp(tInterp > t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3)];
% t05 = [t0s(sampleIdx), tInterp(tInterp > t0s(sampleIdx))];
% t25 = [t0s(sampleIdx)+tPeri0+tPeri1, tInterp(tInterp > t0s(sampleIdx)+tPeri0+tPeri1)];
% t35 = [t0s(sampleIdx)+tPeri0+tPeri1+tPeri2, tInterp(tInterp > t0s(sampleIdx)+tPeri0+tPeri1+tPeri2)];
% 
% solMan = ode89(odeCR3BPEM, [0 t0s(sampleIdx)], qMans(:,sampleIdx), odeOpts);
% qMan = deval(solMan, tMan);
% solTraj0 = ode89(odeCR3BPEM, [t0s(sampleIdx) t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3+tEsc], q0s(:,sampleIdx), odeOpts);
% q05 = deval(solTraj0, t05);
% solArc0 = ode89(odeCR3BPEM, [t0s(sampleIdx) t0s(sampleIdx)+tPeri0], q0s(:,sampleIdx), odeOpts);
% q0 = deval(solArc0, t0);
% if tPeri1 > 0
%     solArc1 = ode89(odeCR3BPEM, [t0s(sampleIdx)+tPeri0 t0s(sampleIdx)+tPeri0+tPeri1], qPeri0, odeOpts);
%     q1 = deval(solArc1, t1);
% end
% solTraj1 = ode89(odeCR3BPEM, [t0s(sampleIdx)+tPeri0+tPeri1 t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3+tEsc], qPeri1, odeOpts);
% q25 = deval(solTraj1, t25);
% if tPeri2 > 0
%     solArc2 = ode89(odeCR3BPEM, [t0s(sampleIdx)+tPeri0+tPeri1 t0s(sampleIdx)+tPeri0+tPeri1+tPeri2], qPeri1, odeOpts);
%     q2 = deval(solArc2, t2);
% end
% solTraj2 = ode89(odeCR3BPEM, [t0s(sampleIdx)+tPeri0+tPeri1+tPeri2 t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3+tEsc], qPeri2, odeOpts);
% q35 = deval(solTraj2, t35);
% solArc3 = ode89(odeCR3BPEM, [t0s(sampleIdx)+tPeri0+tPeri1+tPeri2 t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3], qPeri2, odeOpts);
% q3 = deval(solArc3, t3);
% solTraj3 = ode89(odeCR3BPEM, [t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3 t0s(sampleIdx)+tPeri0+tPeri1+tPeri2+tPeri3+tEsc], qPeri3, odeOpts);
% q4 = deval(solTraj3, t4);
% 
% qManI = rotToP1Inert(muEM, tMan, qMan');
% q0I = rotToP1Inert(muEM, t0, q0');
% if tPeri1 > 0
%     q1I = rotToP1Inert(muEM, t1, q1');
% end
% if tPeri2 > 0
%     q2I = rotToP1Inert(muEM, t2, q2');
% end
% q3I = rotToP1Inert(muEM, t3, q3');
% q4I = rotToP1Inert(muEM, t4, q4');
% q05I = rotToP1Inert(muEM, t05, q05');
% q25I = rotToP1Inert(muEM, t25, q25');
% q35I = rotToP1Inert(muEM, t35, q35');
% qMoonI = rotToP1Inert(muEM, tInterp, ones(length(tInterp), 1)*[1-muEM, 0, 0, 0, 0, 0]);
% 
% disp("Delta-v 1: "+Deltav1*1000*lstarEM/tstarEM+" m/s")
% disp("JC 1: "+JC1)
% disp("Delta-v 2: "+Deltav2*1000*lstarEM/tstarEM+" m/s")
% disp("JC 2: "+JC2)
% disp("Delta-v 3: "+Deltav3*1000*lstarEM/tstarEM+" m/s")
% disp("Total Delta-v: "+(abs(Deltav1)+abs(Deltav2)+abs(Deltav3))*1000*lstarEM/tstarEM+" m/s")
% disp("Total gamma: "+gamma)
% disp("Total TOF: "+tInterp(end)*tstarEM/3600/24+ " d")

% fig18 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% plot3(solOrbit.y(1,:), solOrbit.y(2,:), solOrbit.y(3,:), 'g:', 'DisplayName', "Orbit")
% % scatter3(qOrbits(1,:), qOrbits(2,:), qOrbits(3,:), 20, 'r', 'filled', 'DisplayName', "Orbit")
% scatter3(qMans(1,:), qMans(2,:), qMans(3,:), 20, 'r', 'filled', 'DisplayName', "Step-off")
% scatter3(q0s(1,:), q0s(2,:), q0s(3,:), 20, 'g', 'filled', 'DisplayName', "ICs")
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg18 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg18.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax19 = gca;
% ax19.SortMethod = 'childorder';
% % exportgraphics(fig19, 'EscapeCR3BP_19.png','BackgroundColor', 'k')

% fig19 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% % plot3(rHill.*cos(linspace(0, 2*pi, 1001)), rHill.*sin(linspace(0, 2*pi, 1001)), zeros(1,1001), 'w:', 'DisplayName', "Hills Sphere")
% % plot3(solOrbit.y(1,:), solOrbit.y(2,:), solOrbit.y(3,:), 'g:', 'DisplayName', "Orbit")
% p191 = plot3WithArrows(solOrbit.y(1,:), solOrbit.y(2,:), solOrbit.y(3,:), 'LineType', ':', 'Color', 'g', 'NumArrows', 2, 'ArrowScale', 5);
% set(p191, 'DisplayName', "Orbit")
% scatter3(qMans(1,sampleIdx), qMans(2,sampleIdx), qMans(3,sampleIdx), 20, 'r', 'filled', 'DisplayName', "Step-off")
% % scatter3(q0s(1,sampleIdx), q0s(2,sampleIdx), q0s(3,sampleIdx), 20, 'g', 'filled', 'DisplayName', "IC")
% % plot3(solMan.y(1,:), solMan.y(2,:), solMan.y(3,:), 'm', 'DisplayName', "Orig. Traj.")
% p192 = plot3WithArrows(solMan.y(1,:), solMan.y(2,:), solMan.y(3,:), 'Color', 'm', 'NumArrows', 2, 'ArrowScale', 5);
% set(p192, 'DisplayName', "Orig. Traj.")
% % % plot3(solTraj0.y(1,:), solTraj0.y(2,:), solTraj0.y(3,:), 'm', 'HandleVisibility', 'off')
% % p193 = plot3WithArrows(solTraj0.y(1,:), solTraj0.y(2,:), solTraj0.y(3,:), 'Color', 'm', 'NumArrows', 10, 'ArrowScale', 0.15);
% % set(p193, 'HandleVisibility', 'off')
% % plot3(solArc0.y(1,:), solArc0.y(2,:), solArc0.y(3,:), 'm', 'HandleVisibility', 'off')
% p194 = plot3WithArrows(solArc0.y(1,:), solArc0.y(2,:), solArc0.y(3,:), 'Color', 'm', 'NumArrows', 2, 'ArrowScale', 2);
% set(p194, 'HandleVisibility', 'off')
% if tPeri1 > 0
%     % plot3(solArc1.y(1,:), solArc1.y(2,:), solArc1.y(3,:), 'm', 'HandleVisibility', 'off')
%     p195 = plot3WithArrows(solArc1.y(1,:), solArc1.y(2,:), solArc1.y(3,:), 'Color', 'm', 'NumArrows', 2, 'ArrowScale', 3);
%     set(p195, 'HandleVisibility', 'off')
% end
% if tPeri2 > 0
%     % plot3(solArc2.y(1,:), solArc2.y(2,:), solArc2.y(3,:), 'b', 'DisplayName', "Esc. Traj.")
%     p196 = plot3WithArrows(solArc2.y(1,:), solArc2.y(2,:), solArc2.y(3,:), 'Color', 'b', 'NumArrows', 5, 'ArrowScale', 1.25);
%     set(p196, 'HandleVisibility', 'off')
%     % plot3(solTraj1.y(1,:), solTraj1.y(2,:), solTraj1.y(3,:), 'b', 'HandleVisibility', 'off')
%     p197 = plot3WithArrows(solTraj1.y(1,:), solTraj1.y(2,:), solTraj1.y(3,:), 'Color', 'b', 'NumArrows', 50, 'ArrowScale', 0.15);
%     set(p197, 'HandleVisibility', 'off')
% end
% % plot3(solArc3.y(1,:), solArc3.y(2,:), solArc3.y(3,:), 'c', 'DisplayName', "Flyby Traj.")
% p198 = plot3WithArrows(solArc3.y(1,:), solArc3.y(2,:), solArc3.y(3,:), 'Color', 'c', 'NumArrows', 2, 'ArrowScale', 2);
% set(p198, 'HandleVisibility', 'off')
% % plot3(solTraj2.y(1,:), solTraj2.y(2,:), solTraj2.y(3,:), 'c', 'HandleVisibility', 'off')
% % % p199 = plot3WithArrows(solTraj2.y(1,:), solTraj2.y(2,:), solTraj2.y(3,:), 'Color', 'c', 'NumArrows', 50, 'ArrowScale', 0.05);
% % % set(p199, 'HandleVisibility', 'off')
% % plot3(solTraj3.y(1,:), solTraj3.y(2,:), solTraj3.y(3,:), 'g', 'DisplayName', "Final Traj.")
% p1911 = plot3WithArrows(solTraj3.y(1,:), solTraj3.y(2,:), solTraj3.y(3,:), 'Color', 'g', 'NumArrows', 10, 'ArrowScale', 0.3);
% set(p1911, 'DisplayName', "Final Traj.")
% % % scatter3(qPeri0(1), qPeri0(2), qPeri0(3), 20, 'y', 'filled', 'DisplayName', "Peri. 0")
% if abs(Deltav1) > 0
%     scatter3(qPeri1(1), qPeri1(2), qPeri1(3), 50, 'w', 'filled', '^', 'DisplayName', "Man. 1")
% end
% if abs(Deltav2) > 0
%     scatter3(qPeri2(1), qPeri2(2), qPeri2(3), 50, 'w', 'filled', 's', 'DisplayName', "Man. 2")
% end
% if abs(Deltav3) > 0
%     scatter3(qPeri3(1), qPeri3(2), qPeri3(3), 50, 'w', 'filled', 'd', 'DisplayName', "Man. 3")
% end
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% % axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg19 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg19.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax19 = gca;
% ax19.SortMethod = 'childorder';
% % exportgraphics(fig19, 'EscapeCR3BP_19.png','BackgroundColor', 'k')

% fig20 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE, [0, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% plot3(lstarEM.*cos(linspace(0, 2*pi, 1001)), lstarEM.*sin(linspace(0, 2*pi, 1001)), zeros(1,1001), 'w--', 'DisplayName', "Moon Orbit")
% % plot3(lstarEM*rHill.*cos(linspace(0, 2*pi, 1001)), lstarEM*rHill.*sin(linspace(0, 2*pi, 1001)), zeros(1,1001), 'w:', 'DisplayName', "Hills Sphere")
% scatter3(qManI(1,1)*lstarEM, qManI(1,2)*lstarEM, qManI(1,3)*lstarEM, 20, 'r', 'filled', 'DisplayName', "Step-off")
% % plot3(qManI(:,1).*lstarEM, qManI(:,2).*lstarEM, qManI(:,3).*lstarEM, 'm', 'DisplayName', "Orig. Traj.")
% p201 = plot3WithArrows(qManI(:,1).*lstarEM, qManI(:,2).*lstarEM, qManI(:,3).*lstarEM, 'Color', 'm', 'NumArrows', 2, 'ArrowScale', 1);
% set(p201, 'DisplayName', "Orig. Traj.")
% % % plot3(q05I(:,1).*lstarEM, q05I(:,2).*lstarEM, q05I(:,3).*lstarEM, 'm', 'HandleVisibility', 'off')
% % p202 = plot3WithArrows(q05I(:,1).*lstarEM, q05I(:,2).*lstarEM, q05I(:,3).*lstarEM, 'Color', 'm', 'NumArrows', 10, 'ArrowScale', 1);
% % set(p202, 'HandleVisibility', 'off')
% % plot3(q0I(:,1).*lstarEM, q0I(:,2).*lstarEM, q0I(:,3).*lstarEM, 'm', 'HandleVisibility', 'off')
% p203 = plot3WithArrows(q0I(:,1).*lstarEM, q0I(:,2).*lstarEM, q0I(:,3).*lstarEM, 'Color', 'm', 'NumArrows', 2, 'ArrowScale', 2);
% set(p203, 'HandleVisibility', 'off')
% if tPeri1 > 0
%     % plot3(q1I(:,1).*lstarEM, q1I(:,2).*lstarEM, q1I(:,3).*lstarEM, 'm', 'HandleVisibility', 'off')
%     p204 = plot3WithArrows(q1I(:,1).*lstarEM, q1I(:,2).*lstarEM, q1I(:,3).*lstarEM, 'Color', 'm', 'NumArrows', 2, 'ArrowScale', 1);
%     set(p204, 'HandleVisibility', 'off')
% end
% if tPeri2 > 0
%     % plot3(q2I(:,1).*lstarEM, q2I(:,2).*lstarEM, q2I(:,3).*lstarEM, 'b', 'DisplayName', "Esc. Traj.")
%     p205 = plot3WithArrows(q2I(:,1).*lstarEM, q2I(:,2).*lstarEM, q2I(:,3).*lstarEM, 'Color', 'b', 'NumArrows', 5, 'ArrowScale', 1.5);
%     set(p205, 'HandleVisibility', 'off')
%     % % plot3(q25I(:,1).*lstarEM, q25I(:,2).*lstarEM, q25I(:,3).*lstarEM, 'b', 'HandleVisibility', 'off')
%     % p206 = plot3WithArrows(q25I(:,1).*lstarEM, q25I(:,2).*lstarEM, q25I(:,3).*lstarEM, 'Color', 'b', 'NumArrows', 10, 'ArrowScale', 0.5);
%     % set(p206, 'HandleVisibility', 'off')
% end
% if tPeri3 > 0
%     % plot3(q3I(:,1).*lstarEM, q3I(:,2).*lstarEM, q3I(:,3).*lstarEM, 'c', 'DisplayName', "Flyby Traj.")
%     p207 = plot3WithArrows(q3I(:,1).*lstarEM, q3I(:,2).*lstarEM, q3I(:,3).*lstarEM, 'Color', 'c', 'NumArrows', 2, 'ArrowScale', 1);
%     set(p207, 'HandleVisibility', 'off')
%     % % plot3(q35I(:,1).*lstarEM, q35I(:,2).*lstarEM, q35I(:,3).*lstarEM, 'c', 'HandleVisibility', 'off')
%     % p208 = plot3WithArrows(q35I(:,1).*lstarEM, q35I(:,2).*lstarEM, q35I(:,3).*lstarEM, 'Color', 'c', 'NumArrows', 10, 'ArrowScale', 0.5);
%     % set(p208, 'HandleVisibility', 'off')
% end
% % plot3(q4I(:,1).*lstarEM, q4I(:,2).*lstarEM, q4I(:,3).*lstarEM, 'y', 'DisplayName', "Closer Flyby Traj.")
% p209 = plot3WithArrows(q4I(:,1).*lstarEM, q4I(:,2).*lstarEM, q4I(:,3).*lstarEM, 'Color', 'y', 'NumArrows', 2, 'ArrowScale', 2);
% set(p209, 'HandleVisibility', 'off')
% % % plot3(q45I(:,1).*lstarEM, q45I(:,2).*lstarEM, q45I(:,3).*lstarEM, 'y', 'HandleVisibility', 'off')
% % p2010 = plot3WithArrows(q45I(:,1).*lstarEM, q45I(:,2).*lstarEM, q45I(:,3).*lstarEM, 'Color', 'y', 'NumArrows', 10, 'ArrowScale', 0.25);
% % set(p2010, 'HandleVisibility', 'off')
% % plot3(q5I(:,1).*lstarEM, q5I(:,2).*lstarEM, q5I(:,3).*lstarEM, 'g', 'DisplayName', "Final Traj.")
% p2011 = plot3WithArrows(q5I(:,1).*lstarEM, q5I(:,2).*lstarEM, q5I(:,3).*lstarEM, 'Color', 'g', 'NumArrows', 10, 'ArrowScale', 0.25);
% set(p2011, 'DisplayName', "Final Traj.")
% if abs(Deltav1) > 0
%     scatter3(q2I(1,1)*lstarEM, q2I(1,2)*lstarEM, q2I(1,3)*lstarEM, 50, 'w', 'filled', '^', 'DisplayName', "Man. 1")
% end
% if abs(Deltav2) > 0
%     scatter3(q2I(end,1)*lstarEM, q2I(end,2)*lstarEM, q2I(end,3)*lstarEM, 50, 'w', 'filled', 's', 'DisplayName', "Man. 2")
% end
% if abs(Deltav3) > 0
%     scatter3(q4I(1,1)*lstarEM, q4I(1,2)*lstarEM, q4I(1,3)*lstarEM, 50, 'w', 'filled', '*', 'DisplayName', "Man. 3")
% end
% if abs(Deltav4) > 0
%     scatter3(q5I(1,1)*lstarEM, q5I(1,2)*lstarEM, q5I(1,3)*lstarEM, 50, 'w', 'filled', 'd', 'DisplayName', "Man. 4")
% end
% axis equal
% axis([-1.25 1.25 -1.25 1.25].*lstarEM)
% grid on
% xlabel("$X_{ECI}$ [km]", 'Interpreter', 'latex')
% ylabel("$Y_{ECI}$ [km]", 'Interpreter', 'latex')
% title("Arbitrary ECI", 'Interpreter', 'latex')
% leg20 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg20.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax20 = gca;
% ax20.SortMethod = 'childorder';
% % exportgraphics(fig20, 'EscapeCR3BP_20.png','BackgroundColor', 'k')

%% Assist Escape Animation
% fig21 = figure('Position', [200 100 1200 750]);
% 
% ax21 = gca;
% axis(ax21, 'equal');
% grid(ax21, 'on');
% hold(ax21, 'on');
% 
% xlabel(ax21, "$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel(ax21, "$y$ [E-M ndim]", 'Interpreter', 'latex')
% view(ax21, 2)
% 
% [Earth, ~, ~, ~] = plot3DBodyVid(ax21, "Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% [Moon, ~, ~, ~] = plot3DBodyVid(ax21, "Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% L1 = scatter(ax21, a1EM, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$");
% L2 = scatter(ax21, a2EM, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$");
% orbit = plot(ax21, solOrbit.y(1,:), solOrbit.y(2,:), 'g:', 'DisplayName', "Orbit");
% 
% hist_traj3M = plot(ax21, NaN, NaN, 'g', 'DisplayName', "Final Traj.");
% hist_traj30 = plot(ax21, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj31 = plot(ax21, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj32 = plot(ax21, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj33 = plot(ax21, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj2M = plot(ax21, NaN, NaN, 'c', 'DisplayName', "Flyby Traj.");
% hist_traj20 = plot(ax21, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj21 = plot(ax21, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj22 = plot(ax21, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj1M = plot(ax21, NaN, NaN, 'b', 'DisplayName', "Esc. Traj.");
% hist_traj10 = plot(ax21, NaN, NaN, 'b', 'HandleVisibility', 'off');
% hist_traj11 = plot(ax21, NaN, NaN, 'b', 'HandleVisibility', 'off');
% hist_traj0M = plot(ax21, NaN, NaN, 'm', 'DisplayName', "Orig. Traj.");
% hist_traj00 = plot(ax21, NaN, NaN, 'm', 'HandleVisibility', 'off');
% markDeltav1 = scatter(ax21, NaN, NaN, 50, 'w', 'filled', '^', 'DisplayName', "Maneuver");
% markDeltav2 = scatter(ax21, NaN, NaN, 50, 'w', 'filled', '^', 'HandleVisibility', 'off');
% markDeltav3 = scatter(ax21, NaN, NaN, 50, 'w', 'filled', '^', 'HandleVisibility', 'off');
% 
% mark3 = scatter(ax21, NaN, NaN, 50, 'g', 'filled', 'HandleVisibility', 'off');
% mark2 = scatter(ax21, NaN, NaN, 50, 'c', 'filled', 'HandleVisibility', 'off');
% mark1 = scatter(ax21, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% mark0 = scatter(ax21, NaN, NaN, 50, 'm', 'filled', 'HandleVisibility', 'off');
% 
% xlim(ax21, [-1.25 1.25])
% ylim(ax21, [-1.25 1.25])
% 
% leg21 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% % drawnow;
% % set(leg21.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% 
% tit21 = annotation(fig21, 'textbox', [0.4 0.93 0.25 0.06], 'String', 'Earth-Moon Rot.: t = 0 d.', 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 
% % v = VideoWriter('EscapeCR3BP_assistEscape.mp4', 'MPEG-4');
% % v.FrameRate = 10;
% % v.Quality = 100;
% % open(v);
% 
% step = 20;
% jM = find(tInterp < tMan(end), 1, 'last');
% j0 = find(tInterp < t0(end), 1, 'last');
% j1 = find(tInterp < t1(end), 1, 'last');
% j2 = find(tInterp < t2(end), 1, 'last');
% j3 = find(tInterp < t3(end), 1, 'last');
% for j = [1:step:length(tInterp), length(tInterp)]
%     t = tInterp(j);
%     if t <= tMan(end)
%         set(hist_traj0M, 'XData', qMan(1,1:j), 'YData', qMan(2,1:j));
%         set(mark0, 'XData', qMan(1,j), 'YData', qMan(2,j));
% 
%         set(hist_traj1M, 'XData', qMan(1,1:j), 'YData', qMan(2,1:j));
%         set(mark1, 'XData', qMan(1,j), 'YData', qMan(2,j));
% 
%         set(hist_traj2M, 'XData', qMan(1,1:j), 'YData', qMan(2,1:j));
%         set(mark2, 'XData', qMan(1,j), 'YData', qMan(2,j));
% 
%         set(hist_traj3M, 'XData', qMan(1,1:j), 'YData', qMan(2,1:j));
%         set(mark3, 'XData', qMan(1,j), 'YData', qMan(2,j));
%     elseif (t > t0(1)) && (t <= t0(end))
%         set(hist_traj0M, 'XData', qMan(1,:), 'YData', qMan(2,:));
%         set(hist_traj00, 'XData', q0(1,1:j-jM), 'YData', q0(2,1:j-jM));
%         set(mark0, 'XData', q0(1,j-jM), 'YData', q0(2,j-jM));
% 
%         set(hist_traj1M, 'XData', qMan(1,:), 'YData', qMan(2,:));
%         set(hist_traj10, 'XData', q0(1,1:j-jM), 'YData', q0(2,1:j-jM));
%         set(mark1, 'XData', q0(1,j-jM), 'YData', q0(2,j-jM));
% 
%         set(hist_traj2M, 'XData', qMan(1,:), 'YData', qMan(2,:));
%         set(hist_traj20, 'XData', q0(1,1:j-jM), 'YData', q0(2,1:j-jM));
%         set(mark2, 'XData', q0(1,j-jM), 'YData', q0(2,j-jM));
% 
%         set(hist_traj3M, 'XData', qMan(1,:), 'YData', qMan(2,:));
%         set(hist_traj30, 'XData', q0(1,1:j-jM), 'YData', q0(2,1:j-jM));
%         set(mark3, 'XData', q0(1,j-jM), 'YData', q0(2,j-jM));
%     elseif (t > t1(1)) && (t <= t1(end))
%         set(hist_traj00, 'XData', q05(1,1:j-jM), 'YData', q05(2,1:j-jM));
%         set(mark0, 'XData', q05(1,j-jM), 'YData', q05(2,j-jM));
% 
%         set(hist_traj10, 'XData', q0(1,:), 'YData', q0(2,:));
%         set(hist_traj11, 'XData', q1(1,1:j-j0), 'YData', q1(2,1:j-j0));
%         set(mark1, 'XData', q1(1,j-j0), 'YData', q1(2,j-j0));
% 
%         set(hist_traj20, 'XData', q0(1,:), 'YData', q0(2,:));
%         set(hist_traj21, 'XData', q1(1,1:j-j0), 'YData', q1(2,1:j-j0));
%         set(mark2, 'XData', q1(1,j-j0), 'YData', q1(2,j-j0));
% 
%         set(hist_traj30, 'XData', q0(1,:), 'YData', q0(2,:));
%         set(hist_traj31, 'XData', q1(1,1:j-j0), 'YData', q1(2,1:j-j0));
%         set(mark3, 'XData', q1(1,j-j0), 'YData', q1(2,j-j0));
%     elseif (t > t2(1)) && (t <= t2(end))
%         set(hist_traj00, 'XData', q05(1,1:j-jM), 'YData', q05(2,1:j-jM));
%         set(mark0, 'XData', q05(1,j-jM), 'YData', q05(2,j-jM));
% 
%         set(hist_traj11, 'XData', q25(1,1:j-j1), 'YData', q25(2,1:j-j1));
%         set(mark1, 'XData', q25(1,j-j1), 'YData', q25(2,j-j1));
% 
%         if tPeri1 > 0
%             set(hist_traj21, 'XData', q1(1,:), 'YData', q1(2,:));
%             set(hist_traj31, 'XData', q1(1,:), 'YData', q1(2,:));
%             set(hist_traj41, 'XData', q1(1,:), 'YData', q1(2,:));
%         end
% 
%         set(hist_traj22, 'XData', q2(1,1:j-j1), 'YData', q2(2,1:j-j1));
%         set(mark2, 'XData', q2(1,j-j1), 'YData', q2(2,j-j1));
% 
%         set(hist_traj32, 'XData', q2(1,1:j-j1), 'YData', q2(2,1:j-j1));
%         set(mark3, 'XData', q2(1,j-j1), 'YData', q2(2,j-j1));
% 
%         if abs(Deltav1) > 0
%             set(markDeltav1, 'XData', q2(1,1), 'YData', q2(2,1));
%         end
%     elseif (t > t3(1)) && (t <= t3(end))
%         set(hist_traj00, 'XData', q05(1,1:j-jM), 'YData', q05(2,1:j-jM));
%         set(mark0, 'XData', q05(1,j-jM), 'YData', q05(2,j-jM));
% 
%         set(hist_traj11, 'XData', q25(1,1:j-j1), 'YData', q25(2,1:j-j1));
%         set(mark1, 'XData', q25(1,j-j1), 'YData', q25(2,j-j1));
% 
%         set(hist_traj22, 'XData', q35(1,1:j-j2), 'YData', q35(2,1:j-j2));
%         set(mark2, 'XData', q35(1,j-j2), 'YData', q35(2,j-j2));
% 
%         if tPeri2 > 0
%             set(hist_traj32, 'XData', q2(1,:), 'YData', q2(2,:));
%         end
% 
%         set(hist_traj33, 'XData', q3(1,1:j-j2), 'YData', q3(2,1:j-j2));
%         set(mark3, 'XData', q3(1,j-j2), 'YData', q3(2,j-j2));
% 
%         if abs(Deltav1) > 0
%             set(markDeltav1, 'XData', q2(1,1), 'YData', q2(2,1));
%         end
%         if abs(Deltav2) > 0
%             set(markDeltav2, 'XData', q2(1,end), 'YData', q2(2,end));
%         end
%     elseif (t > t4(1)) && (t <= t4(end))
%         set(hist_traj00, 'XData', q05(1,1:j-jM), 'YData', q05(2,1:j-jM));
%         set(mark0, 'XData', q05(1,j-jM), 'YData', q05(2,j-jM));
% 
%         set(hist_traj11, 'XData', q25(1,1:j-j1), 'YData', q25(2,1:j-j1));
%         set(mark1, 'XData', q25(1,j-j1), 'YData', q25(2,j-j1));
% 
%         set(hist_traj22, 'XData', q35(1,1:j-j2), 'YData', q35(2,1:j-j2));
%         set(mark2, 'XData', q35(1,j-j2), 'YData', q35(2,j-j2));
% 
%         set(hist_traj33, 'XData', q4(1,1:j-j3), 'YData', q4(2,1:j-j3));
%         set(mark3, 'XData', q4(1,j-j3), 'YData', q4(2,j-j3));
% 
%         if abs(Deltav2) > 0
%             set(markDeltav2, 'XData', q2(1,end), 'YData', q2(2,end));
%         end
%         if abs(Deltav3) > 0
%             set(markDeltav3, 'XData', q4(1,1), 'YData', q4(2,1));
%         end
%     else
%         set(hist_traj0, 'XData', q05(1,:), 'YData', q05(2,:));
%         set(mark0, 'XData', q05(1,end), 'YData', q05(2,end));
% 
%         set(hist_traj11, 'XData', q25(1,:), 'YData', q25(2,:));
%         set(mark1, 'XData', q25(1,end), 'YData', q25(2,end));
% 
%         set(hist_traj22, 'XData', q35(1,:), 'YData', q35(2,:));
%         set(mark2, 'XData', q35(1,end), 'YData', q35(2,end));
% 
%         set(hist_traj33, 'XData', q45(1,:), 'YData', q45(2,:));
%         set(mark3, 'XData', q45(1,end), 'YData', q45(2,end));
% 
%         if abs(Deltav3) > 0
%             set(markDeltav3, 'XData', q4(1,1), 'YData', q4(2,1));
%         end
%     end
% 
%     set(tit21, 'String', sprintf('Earth-Moon Rot.: t = %.0f d.', t*tstarEM/3600/24));
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig21));
% end
% 
% % writeVideo(v, getframe(fig21));
% % close(v);

% fig22 = figure('Position', [200 100 1200 750]);
% 
% qManI = qManI';
% q0I = q0I';
% if tPeri1 > 0
%     q1I = q1I';
% end
% if tPeri2 > 0
%     q2I = q2I';
% end
% if tPeri3 > 0
%     q3I = q3I';
% end
% q4I = q4I';
% q05I = q05I';
% q25I = q25I';
% q35I = q35I';
% 
% ax22 = gca;
% axis(ax22, 'equal');
% grid(ax22, 'on');
% hold(ax22, 'on');
% 
% xlabel(ax22, "$X_{ECI}$ [km]", 'Interpreter', 'latex')
% ylabel(ax22, "$Y_{ECI}$ [km]", 'Interpreter', 'latex')
% view(ax22, 2)
% 
% [Earth, ~, ~, ~] = plot3DBodyVid(ax22, "Earth", RE, [0, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% MoonOrbit = plot(ax22, lstarEM.*cos(linspace(0, 2*pi, 1001)), lstarEM.*sin(linspace(0, 2*pi, 1001)), 'w--', 'HandleVisibility', 'off');
% 
% [MoonI, sx_m, sy_m, sz_m] = plot3DBodyVid(ax22, "Moon", 5*Rm, [0, 0, 0]);
% set(MoonI, 'DisplayName', "Moon (x5)")
% 
% hist_traj3MI = plot(ax22, NaN, NaN, 'g', 'DisplayName', "Final Traj.");
% hist_traj30I = plot(ax22, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj31I = plot(ax22, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj32I = plot(ax22, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj33I = plot(ax22, NaN, NaN, 'g', 'HandleVisibility', 'off');
% hist_traj2MI = plot(ax22, NaN, NaN, 'c', 'DisplayName', "Flyby Traj.");
% hist_traj20I = plot(ax22, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj21I = plot(ax22, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj22I = plot(ax22, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj1MI = plot(ax22, NaN, NaN, 'b', 'DisplayName', "Esc. Traj.");
% hist_traj10I = plot(ax22, NaN, NaN, 'b', 'HandleVisibility', 'off');
% hist_traj11I = plot(ax22, NaN, NaN, 'b', 'HandleVisibility', 'off');
% hist_traj0MI = plot(ax22, NaN, NaN, 'm', 'DisplayName', "Orig. Traj.");
% hist_traj00I = plot(ax22, NaN, NaN, 'm', 'HandleVisibility', 'off');
% markDeltav1I = scatter(ax22, NaN, NaN, 50, 'w', 'filled', '^', 'DisplayName', "Maneuver");
% markDeltav2I = scatter(ax22, NaN, NaN, 50, 'w', 'filled', '^', 'HandleVisibility', 'off');
% markDeltav3I = scatter(ax22, NaN, NaN, 50, 'w', 'filled', '^', 'HandleVisibility', 'off');
% 
% mark3I = scatter(ax22, NaN, NaN, 50, 'g', 'filled', 'HandleVisibility', 'off');
% mark2I = scatter(ax22, NaN, NaN, 50, 'c', 'filled', 'HandleVisibility', 'off');
% mark1I = scatter(ax22, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% mark0I = scatter(ax22, NaN, NaN, 50, 'm', 'filled', 'HandleVisibility', 'off');
% 
% xlim(ax22, [-1.25 1.25].*lstarEM)
% ylim(ax22, [-1.25 1.25].*lstarEM)
% 
% leg22 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% % drawnow;
% % set(leg22.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% 
% tit22 = annotation(fig22, 'textbox', [0.4 0.93 0.25 0.06], 'String', 'Arbitrary ECI: t = 0 d.', 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 
% % v = VideoWriter('EscapeCR3BP_assistEscapeInertial.mp4', 'MPEG-4');
% % v.FrameRate = 10;
% % v.Quality = 100;
% % open(v);
% 
% step = 20;
% jM = find(tInterp < tMan(end), 1, 'last');
% j0 = find(tInterp < t0(end), 1, 'last');
% j1 = find(tInterp < t1(end), 1, 'last');
% j2 = find(tInterp < t2(end), 1, 'last');
% j3 = find(tInterp < t3(end), 1, 'last');
% for j = [1:step:length(tInterp), length(tInterp)]
%     t = tInterp(j);
%     if t <= tMan(end)
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj0MI, 'XData', qManI(1,1:j).*lstarEM, 'YData', qManI(2,1:j).*lstarEM);
%         set(mark0I, 'XData', qManI(1,j).*lstarEM, 'YData', qManI(2,j).*lstarEM);
% 
%         set(hist_traj1MI, 'XData', qManI(1,1:j).*lstarEM, 'YData', qManI(2,1:j).*lstarEM);
%         set(mark1I, 'XData', qManI(1,j).*lstarEM, 'YData', qManI(2,j).*lstarEM);
% 
%         set(hist_traj2MI, 'XData', qManI(1,1:j).*lstarEM, 'YData', qManI(2,1:j).*lstarEM);
%         set(mark2I, 'XData', qManI(1,j).*lstarEM, 'YData', qManI(2,j).*lstarEM);
% 
%         set(hist_traj3MI, 'XData', qManI(1,1:j).*lstarEM, 'YData', qManI(2,1:j).*lstarEM);
%         set(mark3I, 'XData', qManI(1,j).*lstarEM, 'YData', qManI(2,j).*lstarEM);
%     elseif (t > t0(1)) && (t <= t0(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj0MI, 'XData', qManI(1,:).*lstarEM, 'YData', qManI(2,:).*lstarEM);
%         set(hist_traj00I, 'XData', q0I(1,1:j-jM).*lstarEM, 'YData', q0I(2,1:j-jM).*lstarEM);
%         set(mark0I, 'XData', q0I(1,j-jM).*lstarEM, 'YData', q0I(2,j-jM).*lstarEM);
% 
%         set(hist_traj1MI, 'XData', qManI(1,:).*lstarEM, 'YData', qManI(2,:).*lstarEM);
%         set(hist_traj10I, 'XData', q0I(1,1:j-jM).*lstarEM, 'YData', q0I(2,1:j-jM).*lstarEM);
%         set(mark1I, 'XData', q0I(1,j-jM).*lstarEM, 'YData', q0I(2,j-jM).*lstarEM);
% 
%         set(hist_traj2MI, 'XData', qManI(1,:).*lstarEM, 'YData', qManI(2,:).*lstarEM);
%         set(hist_traj20I, 'XData', q0I(1,1:j-jM).*lstarEM, 'YData', q0I(2,1:j-jM).*lstarEM);
%         set(mark2I, 'XData', q0I(1,j-jM).*lstarEM, 'YData', q0I(2,j-jM).*lstarEM);
% 
%         set(hist_traj3MI, 'XData', qManI(1,:).*lstarEM, 'YData', qManI(2,:).*lstarEM);
%         set(hist_traj30I, 'XData', q0I(1,1:j-jM).*lstarEM, 'YData', q0I(2,1:j-jM).*lstarEM);
%         set(mark3I, 'XData', q0I(1,j-jM).*lstarEM, 'YData', q0I(2,j-jM).*lstarEM);
%     elseif (t > t1(1)) && (t <= t1(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj00I, 'XData', q05I(1,1:j-jM).*lstarEM, 'YData', q05I(2,1:j-jM).*lstarEM);
%         set(mark0I, 'XData', q05I(1,j-jM).*lstarEM, 'YData', q05I(2,j-jM).*lstarEM);
% 
%         set(hist_traj10I, 'XData', q0I(1,:).*lstarEM, 'YData', q0I(2,:).*lstarEM);
%         set(hist_traj11I, 'XData', q1I(1,1:j-j0).*lstarEM, 'YData', q1I(2,1:j-j0).*lstarEM);
%         set(mark1I, 'XData', q1I(1,j-j0).*lstarEM, 'YData', q1I(2,j-j0).*lstarEM);
% 
%         set(hist_traj20I, 'XData', q0I(1,:).*lstarEM, 'YData', q0I(2,:).*lstarEM);
%         set(hist_traj21I, 'XData', q1I(1,1:j-j0).*lstarEM, 'YData', q1I(2,1:j-j0).*lstarEM);
%         set(mark2I, 'XData', q1I(1,j-j0).*lstarEM, 'YData', q1I(2,j-j0).*lstarEM);
% 
%         set(hist_traj30I, 'XData', q0I(1,:).*lstarEM, 'YData', q0I(2,:).*lstarEM);
%         set(hist_traj31I, 'XData', q1I(1,1:j-j0).*lstarEM, 'YData', q1I(2,1:j-j0).*lstarEM);
%         set(mark3I, 'XData', q1I(1,j-j0).*lstarEM, 'YData', q1I(2,j-j0).*lstarEM);
%     elseif (t > t2(1)) && (t <= t2(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj00I, 'XData', q05I(1,1:j-jM).*lstarEM, 'YData', q05I(2,1:j-jM).*lstarEM);
%         set(mark0I, 'XData', q05I(1,j-jM).*lstarEM, 'YData', q05I(2,j-jM).*lstarEM);
% 
%         set(hist_traj11I, 'XData', q25I(1,1:j-j1).*lstarEM, 'YData', q25I(2,1:j-j1).*lstarEM);
%         set(mark1I, 'XData', q25I(1,j-j1).*lstarEM, 'YData', q25I(2,j-j1).*lstarEM);
% 
%         if tPeri1 > 0
%             set(hist_traj21I, 'XData', q1I(1,:).*lstarEM, 'YData', q1I(2,:).*lstarEM);
%             set(hist_traj31I, 'XData', q1I(1,:).*lstarEM, 'YData', q1I(2,:).*lstarEM);
%             set(hist_traj41I, 'XData', q1I(1,:).*lstarEM, 'YData', q1I(2,:).*lstarEM);
%         end
% 
%         set(hist_traj22I, 'XData', q2I(1,1:j-j1).*lstarEM, 'YData', q2I(2,1:j-j1).*lstarEM);
%         set(mark2I, 'XData', q2I(1,j-j1).*lstarEM, 'YData', q2I(2,j-j1).*lstarEM);
% 
%         set(hist_traj32I, 'XData', q2I(1,1:j-j1).*lstarEM, 'YData', q2I(2,1:j-j1).*lstarEM);
%         set(mark3I, 'XData', q2I(1,j-j1).*lstarEM, 'YData', q2I(2,j-j1).*lstarEM);
% 
%         if abs(Deltav1) > 0
%             set(markDeltav1I, 'XData', q2I(1,1).*lstarEM, 'YData', q2I(2,1).*lstarEM);
%         end
%     elseif (t > t3(1)) && (t <= t3(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj00I, 'XData', q05I(1,1:j-jM).*lstarEM, 'YData', q05I(2,1:j-jM).*lstarEM);
%         set(mark0I, 'XData', q05I(1,j-jM).*lstarEM, 'YData', q05I(2,j-jM).*lstarEM);
% 
%         set(hist_traj11I, 'XData', q25I(1,1:j-j1).*lstarEM, 'YData', q25I(2,1:j-j1).*lstarEM);
%         set(mark1I, 'XData', q25I(1,j-j1).*lstarEM, 'YData', q25I(2,j-j1).*lstarEM);
% 
%         set(hist_traj22I, 'XData', q35I(1,1:j-j2).*lstarEM, 'YData', q35I(2,1:j-j2).*lstarEM);
%         set(mark2I, 'XData', q35I(1,j-j2).*lstarEM, 'YData', q35I(2,j-j2).*lstarEM);
% 
%         if tPeri2 > 0
%             set(hist_traj32I, 'XData', q2I(1,:).*lstarEM, 'YData', q2I(2,:).*lstarEM);
%         end
% 
%         set(hist_traj33I, 'XData', q3I(1,1:j-j2).*lstarEM, 'YData', q3I(2,1:j-j2).*lstarEM);
%         set(mark3I, 'XData', q3I(1,j-j2).*lstarEM, 'YData', q3I(2,j-j2).*lstarEM);
% 
%         if abs(Deltav1) > 0
%             set(markDeltav1I, 'XData', q2I(1,1).*lstarEM, 'YData', q2I(2,1).*lstarEM);
%         end
%         if abs(Deltav2) > 0
%             set(markDeltav2I, 'XData', q2I(1,end).*lstarEM, 'YData', q2I(2,end).*lstarEM);
%         end
%     elseif (t > t4(1)) && (t <= t4(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj00I, 'XData', q05I(1,1:j-jM).*lstarEM, 'YData', q05I(2,1:j-jM).*lstarEM);
%         set(mark0I, 'XData', q05I(1,j-jM).*lstarEM, 'YData', q05I(2,j-jM).*lstarEM);
% 
%         set(hist_traj11I, 'XData', q25I(1,1:j-j1).*lstarEM, 'YData', q25I(2,1:j-j1).*lstarEM);
%         set(mark1I, 'XData', q25I(1,j-j1).*lstarEM, 'YData', q25I(2,j-j1).*lstarEM);
% 
%         set(hist_traj22I, 'XData', q35I(1,1:j-j2).*lstarEM, 'YData', q35I(2,1:j-j2).*lstarEM);
%         set(mark2I, 'XData', q35I(1,j-j2).*lstarEM, 'YData', q35I(2,j-j2).*lstarEM);
% 
%         set(hist_traj33I, 'XData', q4I(1,1:j-j3).*lstarEM, 'YData', q4I(2,1:j-j3).*lstarEM);
%         set(mark3I, 'XData', q4I(1,j-j3).*lstarEM, 'YData', q4I(2,j-j3).*lstarEM);
% 
%         if abs(Deltav2) > 0
%             set(markDeltav2I, 'XData', q2I(1,end).*lstarEM, 'YData', q2I(2,end).*lstarEM);
%         end
%         if abs(Deltav3) > 0
%             set(markDeltav3I, 'XData', q4I(1,1).*lstarEM, 'YData', q4I(2,1).*lstarEM);
%         end
%     else
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj0I, 'XData', q05I(1,:).*lstarEM, 'YData', q05I(2,:).*lstarEM);
%         set(mark0I, 'XData', q05I(1,end).*lstarEM, 'YData', q05I(2,end).*lstarEM);
% 
%         set(hist_traj11I, 'XData', q25I(1,:).*lstarEM, 'YData', q25I(2,:).*lstarEM);
%         set(mark1I, 'XData', q25I(1,end).*lstarEM, 'YData', q25I(2,end).*lstarEM);
% 
%         set(hist_traj22I, 'XData', q35I(1,:).*lstarEM, 'YData', q35I(2,:).*lstarEM);
%         set(mark2I, 'XData', q35I(1,end).*lstarEM, 'YData', q35I(2,end).*lstarEM);
% 
%         set(hist_traj33I, 'XData', q4I(1,:).*lstarEM, 'YData', q4I(2,:).*lstarEM);
%         set(mark3I, 'XData', q4I(1,end).*lstarEM, 'YData', q4I(2,end).*lstarEM);
% 
%         if abs(Deltav3) > 0
%             set(markDeltav3I, 'XData', q4I(1,1).*lstarEM, 'YData', q4I(2,1).*lstarEM);
%         end
%     end
% 
%     set(tit22, 'String', sprintf('Arbitrary ECI: t = %.0f d.', t*tstarEM/3600/24));
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig22));
% end
% 
% % writeVideo(v, getframe(fig22));
% % close(v);

%% Test Trajectory
% xSample = -0.0793587;
% ySample = -0.372745;
% idx = find((abs(xGrid-xSample) < 1E-5) & (abs(yGrid-ySample) < 1E-5))
% Perigee
% idx = 46420 % Direct
% idx = 124010 % Indirect
% idx = 133530 % Failure
% Perilune
% idx = 49642 % Direct
% idx = 113252 % Indirect
% idx = 98165 % Failure

% q = map.q(:,idx);
% % q = initialStates(:,trajIdx);
% disp("Sample IC: ["+q(1)+", "+q(2)+", "+q(3)+", "+q(4)+", "+q(5)+", "+q(6)+"]")
% tau = 2*pi;
% sol = ode89(odeCR3BPEM, [0 tau], q, odeOpts);

% fig2 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% scatter3(sol.y(1,1), sol.y(2,1), sol.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% % p21 = plot3WithArrows(sol.y(1,:), sol.y(2,:), sol.y(3,:), 'Color', colorMap(flags(idx)+1,:));
% p21 = plot3WithArrows(sol.y(1,:), sol.y(2,:), sol.y(3,:), 'Color', 'm');
% % if flags(idx) > 0
% %     periIndices = find(abs(periapsesIndices-idx) < 1E-5);
% %     peris = periapses(:,periIndices(1):periIndices(end));
% %     scatter3(peris(1,:), peris(2,:), peris(3,:), 50, 'm', 'filled', 'DisplayName', "Periapses")
% % end
% set(p21, 'DisplayName', "Sample Traj.")
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.2 1-muEM+0.2 -0.2 0.2])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg2 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg2.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax2 = gca;
% ax2.SortMethod = 'childorder';
% % exportgraphics(fig2, 'EscapeCR3BP_2.png','BackgroundColor', 'k')

%% Trajectory Analysis
% tInterp = [0:(0.1*3600*24/tstarEM):(periTimes(trajIdx)+12*pi), periTimes(trajIdx)+12*pi];
% t0 = [tInterp(tInterp < periTimes(trajIdx)+trajt1), periTimes(trajIdx)+trajt1];
% t1 = [periTimes(trajIdx)+trajt1, tInterp((tInterp > periTimes(trajIdx)+trajt1) & (tInterp < periTimes(trajIdx)+trajt1+trajt2)), periTimes(trajIdx)+trajt1+trajt2];
% t15 = [periTimes(trajIdx)+trajt1, tInterp(tInterp > periTimes(trajIdx)+trajt1)];
% t2 = [periTimes(trajIdx)+trajt1+trajt2, tInterp(tInterp > periTimes(trajIdx)+trajt1+trajt2)];
% 
% solOrbit = ode89(odeCR3BPEM, [0 tOrbit], qOrbit, odeOpts);
% disp("Initial State: ["+trajq0(1)+", "+trajq0(2)+", "+trajq0(3)+", "+trajq0(4)+", "+trajq0(5)+", "+trajq0(6)+"]")
% disp("Original departure energy:"+trajEscE)
% disp("Original departure velocity:"+trajEscv)
% tau = 12*pi;
% sol = ode89(odeCR3BPEM, [0 periTimes(trajIdx)+12*pi], initialStates(:,trajIdx), odeOpts);
% q = deval(sol, tInterp);
% sol0 = ode89(odeCR3BPEM, [0 periTimes(trajIdx)+trajt1], initialStates(:,trajIdx), odeOpts);
% q0 = deval(sol0, t0);
% disp("Delta-v 1: "+trajDeltav1*1000*lstarEM/tstarEM+" m/s")
% disp("Indirect State: ["+trajq1(1)+", "+trajq1(2)+", "+trajq1(3)+", "+trajq1(4)+", "+trajq1(5)+", "+trajq1(6)+"]")
% if trajt2 > 0
%     sol1 = ode89(odeCR3BPEM, [periTimes(trajIdx)+trajt1 periTimes(trajIdx)+trajt1+trajt2], trajq1, odeOpts);
%     q1 = deval(sol1, t1);
% end
% sol15 = ode89(odeCR3BPEM, [periTimes(trajIdx)+trajt1 periTimes(trajIdx)+12*pi], trajq1, odeOpts);
% q15 = deval(sol15, t15);
% disp("Delta-v 2: "+trajDeltav2*1000*lstarEM/tstarEM+" m/s")
% disp("Escape State: ["+trajq2(1)+", "+trajq2(2)+", "+trajq2(3)+", "+trajq2(4)+", "+trajq2(5)+", "+trajq2(6)+"]")
% sol2 = ode89(odeCR3BPEM, [periTimes(trajIdx)+trajt1+trajt2 periTimes(trajIdx)+12*pi], trajq2, odeOpts);
% q2 = deval(sol2, t2);
% disp("New JC: "+trajNewJC)
% disp("New departure energy:"+trajNewEscE)
% disp("New departure velocity:"+trajNewEscv)
% disp("Departure metric:"+(trajNewEscv-trajEscv)/((abs(trajDeltav1)+abs(trajDeltav2))*lstarEM/tstarEM))
% 
% qI = rotToP1Inert(muEM, tInterp, q');
% q0I = rotToP1Inert(muEM, t0, q0');
% if trajt2 > 0
%     q1I = rotToP1Inert(muEM, t1, q1');
% end
% q15I = rotToP1Inert(muEM, t15, q15');
% q2I = rotToP1Inert(muEM, t2, q2');
% qMoonI = rotToP1Inert(muEM, tInterp, ones(length(tInterp), 1)*[1-muEM, 0, 0, 0, 0, 0]);
% 
% fig13 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% % plot3(rHill.*cos(linspace(0, 2*pi, 1001)), rHill.*sin(linspace(0, 2*pi, 1001)), zeros(1,1001), 'w:', 'DisplayName', "Hills Sphere")
% % plot3(solOrbit.y(1,:), solOrbit.y(2,:), solOrbit.y(3,:), 'g:', 'DisplayName', "Orbit")
% p131 = plot3WithArrows(solOrbit.y(1,:), solOrbit.y(2,:), solOrbit.y(3,:), 'LineType', ':', 'Color', 'g', 'NumArrows', 2, 'ArrowScale', 5);
% set(p131, 'DisplayName', "Orbit")
% % plot3(sol.y(1,:), sol.y(2,:), sol.y(3,:), 'm', 'DisplayName', "Orig. Traj.")
% p132 = plot3WithArrows(sol.y(1,:), sol.y(2,:), sol.y(3,:), 'Color', 'm', 'NumArrows', 10, 'ArrowScale', 1);
% set(p132, 'DisplayName', "Orig. Traj.")
% % set(p132, 'DisplayName', "Sample Traj.")
% % scatter(sol1.y(1,1), sol1.y(2,1), 50, 'c', 'filled', 'HandleVisibility', 'off')
% % scatter3(trajPeriStates(1,:), trajPeriStates(2,:), trajPeriStates(3,:), 50, 'c', 'o', 'filled', 'HandleVisibility', 'off')
% plot3(sol0.y(1,:), sol0.y(2,:), sol0.y(3,:), 'b', 'DisplayName', "New Traj.")
% % plot3(sol0.y(1,:), sol0.y(2,:), sol0.y(3,:), 'b', 'DisplayName', "Assisted Traj.")
% % % plot3(sol15.y(1,:), sol15.y(2,:), sol15.y(3,:), 'b', 'HandleVisibility', 'off')
% % p133 = plot3WithArrows(sol15.y(1,:), sol15.y(2,:), sol15.y(3,:), 'Color', 'b', 'NumArrows', 10, 'ArrowScale', 0.2);
% % set(p133, 'HandleVisibility', 'off')
% % % scatter(sol2.y(1,1), sol2.y(2,1), 50, 'c', 'filled', 'HandleVisibility', 'off')
% if trajt2 > 0
%     % plot3(sol1.y(1,:), sol1.y(2,:), sol1.y(3,:), 'b', 'HandleVisibility', 'off')
%     p134 = plot3WithArrows(sol1.y(1,:), sol1.y(2,:), sol1.y(3,:), 'Color', 'b', 'NumArrows', 1, 'ArrowScale', 10);
%     set(p134, 'HandleVisibility', 'off')
% end
% % plot3(sol2.y(1,:), sol2.y(2,:), sol2.y(3,:), 'b', 'HandleVisibility', 'off')
% p135 = plot3WithArrows(sol2.y(1,:), sol2.y(2,:), sol2.y(3,:), 'Color', 'b', 'NumArrows', 2, 'ArrowScale', 0.15);
% % set(p135, 'HandleVisibility', 'off')
% scatter3(sol.y(1,1), sol.y(2,1), sol.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% % scatter3(trajq0(1), trajq0(2), trajq0(3), 50, 'g', 'o', 'filled', 'DisplayName', "Sample Perigee")
% % scatter3(trajq0(1), trajq0(2), trajq0(3), 50, 'm', 'o', 'filled', 'DisplayName', "Initial Peri.")
% if abs(trajDeltav1) > 0
%     scatter3(sol0.y(1,end), sol0.y(2,end), sol0.y(3,end), 50, 'w', 's', 'filled', 'DisplayName', "Man. 1")
% end
% if abs(trajDeltav2) > 0
%     scatter3(sol2.y(1,1), sol2.y(2,1), sol2.y(3,1), 50, 'w', '^', 'filled', 'DisplayName', "Man. 2")
% end
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% % axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg13 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg13.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax13 = gca;
% ax13.SortMethod = 'childorder';
% % exportgraphics(fig13, 'EscapeCR3BP_13.png','BackgroundColor', 'k')
% % exportgraphics(fig13, 'EscapeCR3BP_13.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')
% 
% fig16 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE, [0, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% plot3(lstarEM.*cos(linspace(0, 2*pi, 1001)), lstarEM.*sin(linspace(0, 2*pi, 1001)), zeros(1,1001), 'w--', 'DisplayName', "Moon Orbit")
% % plot3(rHill.*cos(linspace(0, 2*pi, 1001)), rHill.*sin(linspace(0, 2*pi, 1001)), zeros(1,1001), 'w:', 'DisplayName', "Hills Sphere")
% % plot3(qI(:,1).*lstarEM, qI(:,2).*lstarEM, qI(:,3).*lstarEM, 'm', 'DisplayName', "Orig. Traj.")
% p161 = plot3WithArrows(qI(:,1).*lstarEM, qI(:,2).*lstarEM, qI(:,3).*lstarEM, 'Color', 'm', 'NumArrows', 10, 'ArrowScale', 1);
% set(p161, 'DisplayName', "Orig. Traj.")
% % set(p161, 'DisplayName', "Sample Traj.")
% plot3(q0I(:,1).*lstarEM, q0I(:,2).*lstarEM, q0I(:,3).*lstarEM, 'b', 'DisplayName', "New Traj.")
% % plot3(q0I(:,1).*lstarEM, q0I(:,2).*lstarEM, q0I(:,3).*lstarEM, 'b', 'DisplayName', "Assisted Traj.")
% % % plot3(q15I(:,1).*lstarEM, q15I(:,2).*lstarEM, q15I(:,3).*lstarEM, 'b', 'HandleVisibility', 'off')
% % p162 = plot3WithArrows(q15I(:,1), q15I(:,2), q15I(:,3), 'Color', 'b', 'NumArrows', 10, 'ArrowScale', 0.75);
% % set(p162, 'HandleVisibility', 'off')
% if trajt2 > 0
%     % plot3(q1I(:,1).*lstarEM, q1I(:,2).*lstarEM, q1I(:,3).*lstarEM, 'b', 'HandleVisibility', 'off')
%     p163 = plot3WithArrows(q1I(:,1).*lstarEM, q1I(:,2).*lstarEM, q1I(:,3).*lstarEM, 'Color', 'b', 'NumArrows', 1, 'ArrowScale', 2);
%     set(p163, 'HandleVisibility', 'off')
% end
% % plot3(q2I(:,1).*lstarEM, q2I(:,2).*lstarEM, q2I(:,3).*lstarEM, 'b', 'HandleVisibility', 'off')
% p164 = plot3WithArrows(q2I(:,1).*lstarEM, q2I(:,2).*lstarEM, q2I(:,3).*lstarEM, 'Color', 'b', 'NumArrows', 2, 'ArrowScale', 0.25);
% set(p164, 'HandleVisibility', 'off')
% scatter3(qI(1,1)*lstarEM, qI(1,2)*lstarEM, qI(1,3)*lstarEM, 50, 'g', 'filled', 'DisplayName', "Start")
% if abs(trajDeltav1) > 0
%     scatter3(q0I(end,1)*lstarEM, q0I(end,2)*lstarEM, q0I(end,3)*lstarEM, 50, 'w', 's', 'filled', 'DisplayName', "Man. 1")
% end
% if abs(trajDeltav2) > 0
%     scatter3(q2I(1,1)*lstarEM, q2I(1,2)*lstarEM, q2I(1,3)*lstarEM, 50, 'w', '^', 'filled', 'DisplayName', "Man. 2")
% end
% axis equal
% axis([-1.25 1.25 -1.25 1.25].*lstarEM)
% grid on
% xlabel("$X_{ECI}$ [km]", 'Interpreter', 'latex')
% ylabel("$Y_{ECI}$ [km]", 'Interpreter', 'latex')
% title("Arbitrary ECI", 'Interpreter', 'latex')
% leg16 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg16.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax16 = gca;
% ax16.SortMethod = 'childorder';
% % exportgraphics(fig16, 'EscapeCR3BP_16.png','BackgroundColor', 'k')
% % exportgraphics(fig16, 'EscapeCR3BP_16.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% Trajectory Animation
% fig15 = figure('Position', [200 100 1200 750]);
% 
% ax15 = gca;
% axis(ax15, 'equal');
% grid(ax15, 'on');
% hold(ax15, 'on');
% 
% xlabel(ax15, "$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel(ax15, "$y$ [E-M ndim]", 'Interpreter', 'latex')
% view(ax15, 2)
% 
% [Earth, ~, ~, ~] = plot3DBodyVid(ax15, "Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% [Moon, ~, ~, ~] = plot3DBodyVid(ax15, "Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% L1 = scatter(ax15, a1EM, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$");
% L2 = scatter(ax15, a2EM, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$");
% orbit = plot(ax15, solOrbit.y(1,:), solOrbit.y(2,:), 'g:', 'DisplayName', "Orbit");
% 
% hist_traj20 = plot(ax15, NaN, NaN, 'c', 'DisplayName', "2-Man. Traj.");
% hist_traj21 = plot(ax15, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj22 = plot(ax15, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj10 = plot(ax15, NaN, NaN, 'b', 'DisplayName', "1-Man. Traj.");
% hist_traj11 = plot(ax15, NaN, NaN, 'b', 'HandleVisibility', 'off');
% hist_traj0 = plot(ax15, NaN, NaN, 'm', 'DisplayName', "Orig. Traj.");
% Deltav1 = scatter(ax15, NaN, NaN, 50, 'w', 'filled', '^', 'DisplayName', "Maneuver");
% Deltav2 = scatter(ax15, NaN, NaN, 50, 'w', 'filled', '^', 'HandleVisibility', 'off');
% 
% mark2 = scatter(ax15, NaN, NaN, 50, 'c', 'filled', 'HandleVisibility', 'off');
% mark1 = scatter(ax15, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% mark0 = scatter(ax15, NaN, NaN, 50, 'm', 'filled', 'HandleVisibility', 'off');
% 
% xlim(ax15, [-1.25 1.25])
% ylim(ax15, [-1.25 1.25])
% 
% leg15 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% % drawnow;
% % set(leg15.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% 
% tit15 = annotation(fig15, 'textbox', [0.4 0.93 0.25 0.06], 'String', 'Earth-Moon Rot.: t = 0 d.', 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 
% % v = VideoWriter('EscapeCR3BP_assistedTrajectory.mp4', 'MPEG-4');
% % v.FrameRate = 10;
% % v.Quality = 100;
% % open(v);
% 
% step = 10;
% j0 = find(tInterp < t0(end), 1, 'last');
% j1 = find(tInterp < t1(end), 1, 'last');
% for j = [1:step:length(tInterp), length(tInterp)]
%     t = tInterp(j);
%     if t <= t0(end)
%         set(hist_traj0, 'XData', q(1,1:j), 'YData', q(2,1:j));
%         set(mark0, 'XData', q(1,j), 'YData', q(2,j));
% 
%         set(hist_traj10, 'XData', q0(1,1:j), 'YData', q0(2,1:j));
%         set(mark1, 'XData', q0(1,j), 'YData', q0(2,j));
% 
%         set(hist_traj20, 'XData', q0(1,1:j), 'YData', q0(2,1:j));
%         set(mark2, 'XData', q0(1,j), 'YData', q0(2,j));
%     elseif (t > t1(1)) && (t <= t1(end))
%         set(hist_traj0, 'XData', q(1,1:j), 'YData', q(2,1:j));
%         set(mark0, 'XData', q(1,j), 'YData', q(2,j));
% 
%         set(hist_traj10, 'XData', q0(1,:), 'YData', q0(2,:));
%         set(hist_traj11, 'XData', q15(1,1:j-j0), 'YData', q15(2,1:j-j0));
%         set(mark1, 'XData', q15(1,j-j0), 'YData', q15(2,j-j0));
% 
%         set(hist_traj20, 'XData', q0(1,:), 'YData', q0(2,:));
%         set(hist_traj21, 'XData', q1(1,1:j-j0), 'YData', q1(2,1:j-j0));
%         set(mark2, 'XData', q1(1,j-j0), 'YData', q1(2,j-j0));
% 
%         set(Deltav1, 'XData', q1(1,1), 'YData', q1(2,1));
%     elseif (t > t2(1)) && (t <= t2(end))
%         set(hist_traj0, 'XData', q(1,1:j), 'YData', q(2,1:j));
%         set(mark0, 'XData', q(1,j), 'YData', q(2,j));
% 
%         set(hist_traj11, 'XData', q15(1,1:j-j0), 'YData', q15(2,1:j-j0));
%         set(mark1, 'XData', q15(1,j-j0), 'YData', q15(2,j-j0));
% 
%         set(hist_traj21, 'XData', q1(1,:), 'YData', q1(2,:));
%         set(hist_traj22, 'XData', q2(1,1:j-j1), 'YData', q2(2,1:j-j1));
%         set(mark2, 'XData', q2(1,j-j1), 'YData', q2(2,j-j1));
% 
%         set(Deltav2, 'XData', q2(1,1), 'YData', q2(2,1));
%     else
%         set(hist_traj0, 'XData', q(1,:), 'YData', q(2,:));
%         set(mark0, 'XData', q(1,end), 'YData', q(2,end));
% 
%         set(hist_traj11, 'XData', q15(1,:), 'YData', q15(2,:));
%         set(mark1, 'XData', q15(1,end), 'YData', q15(2,end));
% 
%         set(hist_traj22, 'XData', q2(1,:), 'YData', q2(2,:));
%         set(mark2, 'XData', q2(1,end), 'YData', q2(2,end));
%     end
% 
%     set(tit15, 'String', sprintf('Earth-Moon Rot.: t = %.0f d.', t*tstarEM/3600/24));
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig15));
% end

% writeVideo(v, getframe(fig15));
% close(v);

% fig17 = figure('Position', [200 100 1200 750]);
% 
% ax17 = gca;
% axis(ax17, 'equal');
% grid(ax17, 'on');
% hold(ax17, 'on');
% 
% xlabel(ax17, "$X_{ECI}$ [km]", 'Interpreter', 'latex')
% ylabel(ax17, "$Y_{ECI}$ [km]", 'Interpreter', 'latex')
% view(ax17, 2)
% 
% [Earth, ~, ~, ~] = plot3DBodyVid(ax17, "Earth", RE, [0, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% MoonOrbit = plot(ax17, lstarEM.*cos(linspace(0, 2*pi, 1001)), lstarEM.*sin(linspace(0, 2*pi, 1001)), 'w--', 'HandleVisibility', 'off');
% 
% [MoonI, sx_m, sy_m, sz_m] = plot3DBodyVid(ax17, "Moon", 5*Rm, [0, 0, 0]);
% set(MoonI, 'DisplayName', "Moon (x5)")
% 
% hist_traj20I = plot(ax17, NaN, NaN, 'c', 'DisplayName', "2-Man. Traj.");
% hist_traj21I = plot(ax17, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj22I = plot(ax17, NaN, NaN, 'c', 'HandleVisibility', 'off');
% hist_traj10I = plot(ax17, NaN, NaN, 'b', 'DisplayName', "1-Man. Traj.");
% hist_traj11I = plot(ax17, NaN, NaN, 'b', 'HandleVisibility', 'off');
% hist_traj0I = plot(ax17, NaN, NaN, 'm', 'DisplayName', "Orig. Traj.");
% Deltav1I = scatter(ax17, NaN, NaN, 50, 'w', 'filled', '^', 'DisplayName', "Maneuver");
% Deltav2I = scatter(ax17, NaN, NaN, 50, 'w', 'filled', '^', 'HandleVisibility', 'off');
% 
% mark2I = scatter(ax17, NaN, NaN, 50, 'c', 'filled', 'HandleVisibility', 'off');
% mark1I = scatter(ax17, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% mark0I = scatter(ax17, NaN, NaN, 50, 'm', 'filled', 'HandleVisibility', 'off');
% 
% xlim(ax17, [-1.25 1.25].*lstarEM)
% ylim(ax17, [-1.25 1.25].*lstarEM)
% 
% leg17 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% % drawnow;
% % set(leg17.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% 
% tit17 = annotation(fig17, 'textbox', [0.4 0.93 0.25 0.06], 'String', 'Arbitrary ECI: t = 0 d.', 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 
% % v = VideoWriter('EscapeCR3BP_assistedTrajectoryInertial.mp4', 'MPEG-4');
% % v.FrameRate = 10;
% % v.Quality = 100;
% % open(v);
% 
% step = 10;
% j0 = find(tInterp < t0(end), 1, 'last');
% j1 = find(tInterp < t1(end), 1, 'last');
% for j = [1:step:length(tInterp), length(tInterp)]
%     t = tInterp(j);
%     if t <= t0(end)
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj0I, 'XData', qI(1:j,1).*lstarEM, 'YData', qI(1:j,2).*lstarEM);
%         set(mark0I, 'XData', qI(j,1)*lstarEM, 'YData', qI(j,2)*lstarEM);
% 
%         set(hist_traj10I, 'XData', q0I(1:j,1).*lstarEM, 'YData', q0I(1:j,2).*lstarEM);
%         set(mark1I, 'XData', q0I(j,1)*lstarEM, 'YData', q0I(j,2)*lstarEM);
% 
%         set(hist_traj20I, 'XData', q0I(1:j,1).*lstarEM, 'YData', q0I(1:j,2).*lstarEM);
%         set(mark2I, 'XData', q0I(j,1)*lstarEM, 'YData', q0I(j,2)*lstarEM);
%     elseif (t > t1(1)) && (t <= t1(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj0I, 'XData', qI(1:j,1).*lstarEM, 'YData', qI(1:j,2).*lstarEM);
%         set(mark0I, 'XData', qI(j,1)*lstarEM, 'YData', qI(j,2)*lstarEM);
% 
%         set(hist_traj10I, 'XData', q0I(:,1).*lstarEM, 'YData', q0I(:,2).*lstarEM);
%         set(hist_traj11I, 'XData', q15I(1:j-j0,1).*lstarEM, 'YData', q15I(1:j-j0,2).*lstarEM);
%         set(mark1I, 'XData', q15I(j-j0,1)*lstarEM, 'YData', q15I(j-j0,2)*lstarEM);
% 
%         set(hist_traj20I, 'XData', q0I(:,1).*lstarEM, 'YData', q0I(:,2).*lstarEM);
%         set(hist_traj21I, 'XData', q1I(1:j-j0,1).*lstarEM, 'YData', q1I(1:j-j0,2).*lstarEM);
%         set(mark2I, 'XData', q1I(j-j0,1)*lstarEM, 'YData', q1I(j-j0,2)*lstarEM);
% 
%         set(Deltav1I, 'XData', q1I(1,1)*lstarEM, 'YData', q1I(1,2)*lstarEM);
%     elseif (t > t2(1)) && (t <= t2(end))
%         set(MoonI, 'XData', sx_m+qMoonI(j,1)*lstarEM, 'YData', sy_m+qMoonI(j,2)*lstarEM);
% 
%         set(hist_traj0I, 'XData', qI(1:j,1).*lstarEM, 'YData', qI(1:j,2).*lstarEM);
%         set(mark0I, 'XData', qI(j,1)*lstarEM, 'YData', qI(j,2)*lstarEM);
% 
%         set(hist_traj11I, 'XData', q15I(1:j-j0,1).*lstarEM, 'YData', q15I(1:j-j0,2).*lstarEM);
%         set(mark1I, 'XData', q15I(j-j0,1)*lstarEM, 'YData', q15I(j-j0,2)*lstarEM);
% 
%         set(hist_traj21I, 'XData', q1I(:,1).*lstarEM, 'YData', q1I(:,2).*lstarEM);
%         set(hist_traj22I, 'XData', q2I(1:j-j1,1).*lstarEM, 'YData', q2I(1:j-j1,2).*lstarEM);
%         set(mark2I, 'XData', q2I(j-j1,1)*lstarEM, 'YData', q2I(j-j1,2)*lstarEM);
% 
%         set(Deltav2I, 'XData', q2I(1,1)*lstarEM, 'YData', q2I(1,2)*lstarEM);
%     else
%         set(MoonI, 'XData', sx_m+qMoonI(end,1)*lstarEM, 'YData', sy_m+qMoonI(end,2)*lstarEM);
% 
%         set(hist_traj0I, 'XData', qI(:,1).*lstarEM, 'YData', qI(:,2).*lstarEM);
%         set(mark0I, 'XData', qI(end,1)*lstarEM, 'YData', qI(end,2)*lstarEM);
% 
%         set(hist_traj11, 'XData', q15I(:,1).*lstarEM, 'YData', q15I(:,2).*lstarEM);
%         set(mark1, 'XData', q15I(end,1)*lstarEM, 'YData', q15I(end,2)*lstarEM);
% 
%         set(hist_traj22, 'XData', q2I(:,1).*lstarEM, 'YData', q2I(:,2).*lstarEM);
%         set(mark2, 'XData', q2I(end,1)*lstarEM, 'YData', q2I(end,2)*lstarEM);
%     end
% 
%     set(tit17, 'String', sprintf('Arbitrary ECI: t = %.0f d.', t*tstarEM/3600/24));
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig17));
% end
% 
% % writeVideo(v, getframe(fig17));
% % close(v);

%% High-Energy Analysis
% trajApo = trajApoStates(:,9);
% disp("Initial State: ["+trajApo(1)+", "+trajApo(2)+", "+trajApo(3)+", "+trajApo(4)+", "+trajApo(5)+", "+trajApo(6)+"]")
% tau = 12*pi;
% sol = ode89(odeCR3BPEM, [0 tau], trajApo, odeOpts);
% trajPeri = trajPeriStates(:,10);
% vMag = norm(trajPeri(4:6));
% vhat = trajPeri(4:6)./vMag;
% DeltavHigh = 1000*tstarEM/lstarEM/1000;
% qHigh1 = trajPeri;
% qHigh1(4:6) = vhat.*(vMag+DeltavHigh);
% disp("Delta-v 1: "+DeltavHigh*1000*lstarEM/tstarEM+" m/s")
% disp("Altered Perigee State: ["+qHigh1(1)+", "+qHigh1(2)+", "+qHigh1(3)+", "+qHigh1(4)+", "+qHigh1(5)+", "+qHigh1(6)+"]")
% tau1 = 2*pi;
% sol1 = ode89(odeCR3BPEM, [0 tau1], qHigh1, odeOpts);
% vMagApo = norm(trajApo(4:6));
% vhatApo = trajApo(4:6)./vMagApo;
% DeltavApo = 500*tstarEM/lstarEM/1000;
% qApo = trajApo;
% qApo(4:6) = vhatApo.*(vMagApo+DeltavApo);
% disp("Delta-v Apo: "+DeltavApo*1000*lstarEM/tstarEM+" m/s")
% disp("Altered Apogee State: ["+qApo(1)+", "+qApo(2)+", "+qApo(3)+", "+qApo(4)+", "+qApo(5)+", "+qApo(6)+"]")
% tauApo = 0.5*pi;
% solApo = ode89(odeCR3BPEM, [0 tauApo], qApo, odeOpts);
% newIdx = 45;
% trajPeriNew = solApo.y(:,newIdx);
% vMagNew = norm(trajPeriNew(4:6));
% vhatNew = trajPeriNew(4:6)./vMagNew;
% DeltavHighNew = DeltavHigh-DeltavApo;
% qHigh2 = trajPeriNew;
% qHigh2(4:6) = vhatNew.*(vMagNew+DeltavHighNew);
% disp("Delta-v 2: "+DeltavHighNew*1000*lstarEM/tstarEM+" m/s")
% disp("New Altered Perigee State: ["+qHigh2(1)+", "+qHigh2(2)+", "+qHigh2(3)+", "+qHigh2(4)+", "+qHigh2(5)+", "+qHigh2(6)+"]")
% tau2 = 2*pi;
% sol2 = ode89(odeCR3BPEM, [0 tau2], qHigh2, odeOpts);
% 
% fig14 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% % plot3(sol.y(1,:), sol.y(2,:), sol.y(3,:), 'm', 'DisplayName', "Orig. Traj.")
% p141 = plot3WithArrows(sol.y(1,:), sol.y(2,:), sol.y(3,:), 'Color', 'm', 'NumArrows', 10, 'ArrowScale', 1);
% set(p141, 'DisplayName', "Orig. Traj.")
% scatter3(trajApo(1), trajApo(2), trajApo(3), 50, 'r', 'o', 'filled', 'DisplayName', "IC")
% scatter3(trajPeri(1), trajPeri(2), trajPeri(3), 50, 'g', 'o', 'filled', 'DisplayName', "Sample Peri.")
% % plot3(sol1.y(1,:), sol1.y(2,:), sol1.y(3,:), 'b', 'DisplayName', "1-Man. Traj.")
% p142 = plot3WithArrows(sol1.y(1,:), sol1.y(2,:), sol1.y(3,:), 'Color', 'b', 'NumArrows', 3, 'ArrowScale', 0.1);
% set(p142, 'DisplayName', "1-Man. Traj.")
% scatter3(sol1.y(1,1), sol1.y(2,1), sol1.y(3,1), 50, 'w', '^', 'filled', 'DisplayName', "Peri. Man.")
% % plot3(solApo.y(1,:), solApo.y(2,:), solApo.y(3,:), 'g', 'DisplayName', "2-Man. Traj.")
% p143 = plot3WithArrows(solApo.y(1,1:newIdx), solApo.y(2,1:newIdx), solApo.y(3,1:newIdx), 'Color', 'g', 'NumArrows', 1, 'ArrowScale', 3);
% set(p143, 'DisplayName', "2-Man. Traj.")
% % plot3(sol2.y(1,:), sol2.y(2,:), sol2.y(3,:), 'g', 'HandleVisibility', 'off')
% p144 = plot3WithArrows(sol2.y(1,:), sol2.y(2,:), sol2.y(3,:), 'Color', 'g', 'NumArrows', 2, 'ArrowScale', 0.1);
% set(p144, 'HandleVisibility', 'off')
% scatter3(solApo.y(1,1), solApo.y(2,1), solApo.y(3,1), 50, 'w', 's', 'filled', 'DisplayName', "Apo. Man.")
% scatter3(sol2.y(1,1), sol2.y(2,1), sol2.y(3,1), 50, 'w', '*', 'DisplayName', "New Peri. Man.")
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% % axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg14 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg14.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax14 = gca;
% ax14.SortMethod = 'childorder';
% % exportgraphics(fig14, 'EscapeCR3BP_14.png','BackgroundColor', 'k')

%% Import Escape Analysis Data
% analysisData = load('../PhDScripts/Output/EscapeAnalysisCR3BP.mat');
% q0s_filt0 = analysisData.esc0q0;
% tfs_filt0 = analysisData.esc0tf;
% Es_filt0 = analysisData.esc0E;
% ds_filt0 = analysisData.esc0d;
% nFilt0 = length(Es_filt0);
% q0s_filt1 = analysisData.esc1q0;
% tfs_filt1 = analysisData.esc1tf;
% Es_filt1 = analysisData.esc1E;
% nFilt1 = length(Es_filt1);
% E_min = min([Es_filt0; Es_filt1]);
% E_max = max([Es_filt0; Es_filt1]);
% d_min = min(ds_filt0);
% d_max = max(ds_filt0);
% 
% Deltav2s = analysisData.Deltav2s;
% Deltav2bs = analysisData.Deltav2bs;
% escEs = analysisData.EscapeEs;
% escvs = analysisData.Escapevs;
% escEbs = analysisData.EscapeEbs;
% escvbs = analysisData.Escapevbs;
% Deltav3s = analysisData.Deltav3s;
% totDeltavs = analysisData.totalDeltavs;
% DeltaEs = analysisData.DeltaEs;
% gammas = analysisData.metrics;
% gammabs = analysisData.metricbs;
% 
% escE = analysisData.escE;
% escv = analysisData.escv;
% Deltav1 = analysisData.Deltav1;
% Deltav2 = analysisData.Deltav2;
% qMan = analysisData.qMan;
% newJC = analysisData.newJC;
% newEscE = analysisData.newEscE;
% newEscv = analysisData.newEscv;

%% Escape Analysis
% fig8 = figure("Position", [200 100 1200 750]);
% hold on
% % scatter(Deltav2s.*1000.*lstarEM./tstarEM, escvs, 20, 'filled', 'DisplayName', "Direct")
% % scatter(Deltav2bs.*1000.*lstarEM./tstarEM, escvbs, 20, 'filled', 'DisplayName', "Indirect")
% % scatter(Deltav2s.*1000.*lstarEM./tstarEM, Deltav3s.*1000.*lstarEM./tstarEM, 20, 'filled', 'DisplayName', "Direct")
% % scatter(Deltav2s.*1000.*lstarEM./tstarEM, totDeltavs.*1000.*lstarEM./tstarEM, 20, 'filled', 'DisplayName', "Direct")
% % scatter(Deltav2s.*1000.*lstarEM./tstarEM, gammas, 20, 'filled', 'DisplayName', "Direct")
% % scatter(Deltav2bs.*1000.*lstarEM./tstarEM, gammabs, 20, 'filled', 'DisplayName', "Indirect")
% scatter(Deltav2s.*1000.*lstarEM./tstarEM, DeltaEs, 20, 'filled', 'HandleVisibility', 'off')
% % scatter(Deltav2s.*1000.*lstarEM./tstarEM, flybys, 20, 'filled', 'HandleVisibility', 'off')
% % ylim([-60 60])
% xlabel("$\Delta v_{1}$ [m/s]", 'Interpreter', 'latex')
% % xlabel("JC", 'Interpreter', 'latex')
% % ylabel("$\mathcal{v}_{dep}$ [km/s]", 'Interpreter', 'latex')
% % ylabel("$\Delta v_{2}$ [m/s]", 'Interpreter', 'latex')
% % ylabel("$\Sigma\Delta v$ [m/s]", 'Interpreter', 'latex')
% % ylabel("$\gamma_{esc}$", 'Interpreter', 'latex')
% % ylabel("$d\mathcal{E}_{esc}/d\alpha$ [km/s]", 'Interpreter', 'latex')
% ylabel("$d\Sigma\Delta v/d\alpha$ [m/s]", 'Interpreter', 'latex')
% % ylabel("$r_{p}$ [km]", 'Interpreter', 'latex')
% title("Maneuver Optimization", 'Interpreter', 'latex')
% % leg8 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax8 = gca;
% ax8.SortMethod = 'childorder';
% % exportgraphics(fig8, 'EscapeCR3BP_8.png', 'BackgroundColor', 'k')

% qOrig = map.q(:,idx);
% disp("IC: ["+qOrig(1)+", "+qOrig(2)+", "+qOrig(3)+", "+qOrig(4)+", "+qOrig(5)+", "+qOrig(6)+"]")
% disp("Original departure energy:"+escE)
% disp("Original departure velocity:"+escv)
% tauOrig = 12*pi;
% solOrig = ode89(odeCR3BPEM, [0 tauOrig], qOrig, odeOpts);

% % % Deltav1
% % q1 = qMan;
% % disp("Delta-v 1: "+Deltav1*1000*lstarEM/tstarEM+" m/s")
% % disp("Maneuver 1 state: ["+q1(1)+", "+q1(2)+", "+q1(3)+", "+q1(4)+", "+q1(5)+", "+q1(6)+"]")
% % tauAssist1 = 10*pi;
% % solAssist1 = ode89(odeCR3BPEM, [0 tauAssist1], q1, odeOpts);
% 
% % Deltav2
% % q2 = qMan;
% % Deltav2 = 1000*tstarEM/1000/lstarEM;
% q2 = qOrig;
% Deltav2 = Deltav2s(85);
% v2Mag = norm(q2(4:6));
% vhat2 = q2(4:6)./v2Mag;
% v2MagNew = v2Mag+Deltav2;
% q2(4:6) = vhat2.*v2MagNew;
% disp("Delta-v 2: "+Deltav2*1000*lstarEM/tstarEM+" m/s")
% disp("Maneuver 2 state: ["+q2(1)+", "+q2(2)+", "+q2(3)+", "+q2(4)+", "+q2(5)+", "+q2(6)+"]")
% tauAssist2 = 12*pi;
% solAssist2 = ode89(odeCR3BPEM, [0 tauAssist2], q2, odeOpts);
% 
% disp("New JC: "+newJC)
% disp("New departure energy:"+newEscE)
% disp("New departure velocity:"+newEscv)
% 
% fig9 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% scatter3(solOrig.y(1,1), solOrig.y(2,1), solOrig.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% % scatter3(qMan(1), qMan(2), qMan(3), 50, 'w', 'filled', '^', 'DisplayName', "Maneuver")
% % p91 = plot3WithArrows(solOrig.y(1,:), solOrig.y(2,:), solOrig.y(3,:), 'Color', colorMap(flags(idx)+1,:));
% % set(p91, 'DisplayName', "Original Traj.")
% plot3(solOrig.y(1,:), solOrig.y(2,:), solOrig.y(3,:), 'Color', colorMap(flags(idx)+1,:), 'DisplayName', "Original Traj.")
% % % p92 = plot3WithArrows(solAssist1.y(1,:), solAssist1.y(2,:), solAssist1.y(3,:), 'b');
% % % set(p92, 'DisplayName', "Assisted Traj.")
% % plot3(solAssist1.y(1,:), solAssist1.y(2,:), solAssist1.y(3,:), 'b', 'DisplayName', "Assisted Traj.")
% % p93 = plot3WithArrows(solAssist2.y(1,:), solAssist2.y(2,:), solAssist2.y(3,:), 'b');
% % set(p93, 'DisplayName', "Assisted Traj.")
% plot3(solAssist2.y(1,:), solAssist2.y(2,:), solAssist2.y(3,:), 'b', 'DisplayName', "Assisted Traj.")
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.2 1-muEM+0.2 -0.2 0.2])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg9 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg9.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax9 = gca;
% ax9.SortMethod = 'childorder';
% % exportgraphics(fig9, 'EscapeCR3BP_9.png','BackgroundColor', 'k')

%% Import Cluster Data
% clusterData = load('../PhDScripts/Output/ClusterTrajectoriesCR3BP.mat');
% clusters = clusterData.clusters;
% k = max(clusters);

%% Clustering
% clusterColor = viridis(k);
% cluster = 1;
% 
% fig11 = figure("Position", [200 100 1200 750]);
% hold on
% % for j = 1:nFilt0
% %     q = q0s_filt0(:,j);
% %     tau = tfs_filt0(j);
% %     [~, rout] = mexCR3BP(q, [0 tau], muEM, 1E-12, 1E-12, 1E-10);
% %     if clusters(j) == cluster
% %         plot3(rout(:,1), rout(:,2), rout(:,3), 'Color', [clusterColor(cluster,:), 0.1], 'LineWidth', 1, 'HandleVisibility', 'off')
% %     % else
% %         % plot3(rout(:,1), rout(:,2), rout(:,3), 'Color', [0.5, 0.5, 0.5, 0.05], 'LineWidth', 1, 'HandleVisibility', 'off')
% %     end
% % end
% scatter(q0s_filt0(1,:), q0s_filt0(2,:), 1.75, clusterColor(clusters,:), 'filled', 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% colormap(clusterColor)
% cb11 = colorbar;
% clim([0.5 double(k)+0.5])
% cb11.Ticks = 1:k;
% ylabel(cb11, "Clusters", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb11.Label.Position = cb11.Label.Position+[-1.5 double(k)/2 0];
% leg11 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg11.Position = leg11.Position+[0.08 0 0 0];
% drawnow;
% set(leg11.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax11 = gca;
% ax11.SortMethod = 'childorder';
% % exportgraphics(fig11, 'EscapeCR3BP_11.png','BackgroundColor', 'k')

%% Escape Analysis Figure
% mask = q0s_filt0(1,:) < 0.93;
% 
% nFilt = sum(mask);
% qs = q0s_filt0(:,mask);
% Es = Es_filt0(mask);
% tfs = tfs_filt0(mask);
% 
% colors = nebula(1000);
% % pointColors = zeros(nFilt0, 3);
% % parfor j = 1:nFilt0
% %     pointColors(j,:) = getColor(colors, ds_filt0(j), [0, ceil(d_max/10000)*10000]);
% % end
% pointColors = zeros(nFilt, 3);
% minE = min(Es);
% maxE = max(Es);
% parfor j = 1:nFilt
%     pointColors(j,:) = getColor(colors, Es(j), [minE, maxE]);
% end
% % pointColors2 = zeros(nFilt2, 3);
% % parfor j = 1:nFilt2
% %     pointColors2(j,:) = getColor(colors, Es_filt2(j), [E_min, E_max]);
% % end
% 
% fig5 = figure("Position", [200 100 1200 750]);
% hold on
% % for j = 1:nFilt
% %     % if clusters(j) == cluster
% %         q = qs(:,j);
% %         tau = tfs(j);
% %         [~, rout] = mexCR3BP(q, [0 tau], muEM, 1E-12, 1E-12, 1E-10);
% %         % plot3(rout(:,1), rout(:,2), rout(:,3), 'Color', [0.5, 0.5, 0.5, 0.1], 'LineWidth', 1, 'HandleVisibility', 'off')
% %         plot3(rout(:,1), rout(:,2), rout(:,3), 'Color', [pointColors(j,:), 0.1], 'LineWidth', 1, 'HandleVisibility', 'off')
% %         % scatter3(rout(1,1), rout(1,2), rout(1,3), 1.75, clusterColor(cluster,:), 'filled', 'HandleVisibility', 'off')
% %     % end
% % end
% % scatter3(q0s_filt0(1,:), q0s_filt0(2,:), q0s_filt0(3,:), 1.75, color, 'filled', 'HandleVisibility', 'off')
% scatter3(qs(1,:), qs(2,:), qs(3,:), 1.75, pointColors, 'filled', 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.", 'Interpreter', 'latex')
% colormap(nebula)
% cb5 = colorbar;
% clim([minE maxE])
% ylabel(cb5, "$\mathcal{E}_{Hill}$ [km$^{2}$/s$^{2}$]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb5.Label.Position = cb5.Label.Position+[-3.4 0.14 0];
% % clim([0 ceil(d_max/10000)])
% % cb5.Ticks = 0:1:ceil(d_max/10000);
% % ylabel(cb5, "Perilune [km x$10^{4}$]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% % cb5.Label.Position = cb5.Label.Position+[-2 4.1 0];
% leg5 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg5.Position = leg5.Position+[0.08 0 0 0];
% drawnow;
% set(leg5.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax5 = gca;
% ax5.SortMethod = 'childorder';
% % exportgraphics(fig5, 'EscapeCR3BP_5.png','BackgroundColor', 'w')

%% Import JC Volume Data
volumeFile = 'E:/ApseMapData/CR3BPJCVolume_1_peri_pro_500_2.9_3.17.mat';
volumeDataFile = 'CR3BPJCVolume_1_peri_pro_500_2.9_3.17_new.mat';

% volumeFields = who('-file', volumeFile);
% nVolume = length(volumeFields);
% sampleData = load(volumeFile, volumeFields{1});
% sampleFields = fieldnames(sampleData);
% sampleMap = sampleData.(sampleFields{1});
% rSample = size(sampleMap.flags, 1);
% cSample = size(sampleMap.flags, 2);
% mixedJCVolume = zeros(nVolume, 1);
% parfor j = 1:nVolume
%     volumeData = load(volumeFile, volumeFields{j});
%     volumeDataFields = fieldnames(volumeData);
%     volumeMap = volumeData.(volumeDataFields{1});
%     mixedJCVolume(j, 1) = volumeMap.JC;
% end
% [JCVolume, sortJCIdx] = sort(mixedJCVolume, 'descend');
% clear mixedJCVolume
% sortedFields = volumeFields(sortJCIdx);
% countsVolume = zeros(nVolume, rSample, cSample);
% flagsVolume = zeros(nVolume, rSample, cSample);
% qVolume = zeros(6, rSample*cSample, nVolume);
% parfor j = 1:nVolume
%     volumeData = load(volumeFile, sortedFields{j});
%     volumeDataFields = fieldnames(volumeData);
%     volumeMap = volumeData.(volumeDataFields{1});
%     countsVolume(j,:) = reshape(volumeMap.counts, 1, rSample, cSample);
%     flagsVolume(j,:) = reshape(volumeMap.flags, 1, rSample, cSample);
%     qVolume(:,:,j) = volumeMap.q;
% end

%% Save JC Volume Data
% save(volumeDataFile, "JCVolume", "countsVolume", "flagsVolume", "qVolume", "-v7.3");

%% Load JC Volume Data
load(volumeDataFile, "JCVolume", "flagsVolume", "qVolume");
nVolume = length(JCVolume);
nSample = size(qVolume, 2);
disp("Successfully loaded volume data from MAT file!")

%% JC Volume
% xVolume = squeeze(qVolume(1,:,:))';
% yVolume = squeeze(qVolume(2,:,:))';
% lobe = 0;
% lobeMask = (flagsVolume == lobe);
% [row, col] = find(lobeMask);
% xFilt = xVolume(lobeMask);
% yFilt = yVolume(lobeMask);
% zFilt = JCVolume(row);
% 
% % fig20 = figure("Position", [200 100 1200 750]);
% % hold on
% % % scatter3(xFilt, yFilt, zFilt, 1.75, colorMap(lobe+1,:), 'filled', 'HandleVisibility', 'off')
% % scatter3(xFilt, yFilt, zFilt, 1.75, zFilt, 'filled', 'HandleVisibility', 'off')
% % scatter3(xFilt, yFilt, 2.8*ones(size(xFilt)), 1.75, 0.5*ones(1,3), 'filled', 'HandleVisibility', 'off')
% % d20 = daspect;
% % daspect([1, 1, d20(3)/5])
% % xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% % ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % zlabel("$JC$", 'Interpreter', 'latex')
% % title("JC Volume: Lobe "+lobe, 'Interpreter', 'latex')
% % colormap(viridis)
% % cb20 = colorbar;
% % clim([2.9 3.17])
% % cb20.Ticks = 2.9:0.03:3.17;
% % ylabel(cb20, "$JC$", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% % cb20.Label.Position = cb20.Label.Position+[-3 0.14 0];
% % % leg20 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% % % drawnow;
% % % set(leg20.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% % grid on
% % set(gca, 'Color', 'k');
% % view(3)
% % % view([-1 1 1])
% % % view([1 1 1])
% % % view([1 -1 1])
% % hold off
% % % ax20 = gca;
% % % ax20.SortMethod = 'childorder';
% % % exportgraphics(fig20, 'EscapeCR3BP_20.png', 'BackgroundColor', 'k')
% % % exportgraphics(fig20, 'EscapeCR3BP_20.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')
% 
% X = xVolume(1,:);
% Y = yVolume(1,:);
% JCGrid = repmat(JCVolume(:), 1, size(flagsVolume, 2));
% JCMask = nan(size(flagsVolume));
% JCMask(flagsVolume == lobe) = JCGrid(flagsVolume == lobe);
% maxJC = max(JCMask, [], 1);
% validIdx = ~isnan(maxJC);
% xClean = X(validIdx);
% yClean = Y(validIdx);
% zClean = maxJC(validIdx);
% xGrid = linspace(-1.2, 1.2, 500);
% yGrid = linspace(-1.2, 1.2, 500);
% d = xGrid(2)-xGrid(1);
% JCMat = nan(500, 500);
% colIdx = round((xClean-xGrid(1))/d)+1;
% rowIdx = round((yClean-yGrid(1))/d)+1;
% linearIdx = sub2ind(size(JCMat), rowIdx, colIdx);
% JCMat(linearIdx) = zClean;
% 
% fig21 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xClean, yClean, 1.75, zClean, 'filled', 'HandleVisibility', 'off')
% contour(xGrid, yGrid, JCMat, 10, 'LineColor', 0.3*ones(3,1), 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.: JC = "+JC, 'Interpreter', 'latex')
% colormap(viridis)
% cb21 = colorbar;
% clim([2.9 3.17])
% cb21.Ticks = 2.9:0.03:3.17;
% ylabel(cb21, "$JC$", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb21.Label.Position = cb21.Label.Position+[-3 0.14 0];
% leg21 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg21.Position = leg21.Position+[0.07 0 0 0];
% drawnow;
% set(leg21.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax21 = gca;
% ax21.SortMethod = 'childorder';
% % exportgraphics(fig21, 'EscapeCR3BP_21.png', 'BackgroundColor', 'w')
% % exportgraphics(fig21, 'EscapeCR3BP_21.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% JC Animation
% fig3 = figure('Position', [200 100 1200 750]);
% 
% ax3 = gca;
% axis(ax3, 'equal');
% grid(ax3, 'off');
% hold(ax3, 'on');
% 
% xlabel(ax3, "$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel(ax3, "$y$ [E-M ndim]", 'Interpreter', 'latex')
% view(ax3, 2)
% 
% % [Earth, ~, ~, ~] = plot3DBodyVid(ax3, "Earth", RE/lstarEM, [-muEM, 0, 0]);
% % set(Earth, 'DisplayName', "Earth")
% [Moon, ~, ~, ~] = plot3DBodyVid(ax3, "Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% 
% % scatSize = 1.75;
% scatSize = 7.5;
% hist3 = scatter(NaN(1, nSample), NaN(1, nSample), scatSize, repmat(colorMap(7,:), nSample, 1), 'filled', 'HandleVisibility', 'off');
% 
% % xlim(ax3, [-1.25 1.25])
% % ylim(ax3, [-1.25 1.25])
% xlim(ax3, [1-muEM-0.3 1-muEM+0.3])
% ylim(ax3, [-0.3 0.3])
% 
% scatter(nan, nan, 20, colorMap(7,:), 'filled', 'DisplayName', "Capture")
% scatter(nan, nan, 20, colorMap(8,:), 'filled', 'DisplayName', "Impact")
% scatter(nan, nan, 20, colorMap(10,:), 'filled', 'DisplayName', "ZVC")
% colormap(colorMap(1:6,:))
% cb3 = colorbar;
% clim([-0.5 5.5])
% cb3.Ticks = 0:5;
% cb3.TickLabels = [string(0:4), "5+"];
% ylabel(cb3, "Periapses", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb3.Label.Position = cb3.Label.Position+[-2.3 3.1 0];
% leg3 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg3.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% 
% tit3 = annotation(fig3, 'textbox', [0.4 0.93 0.2 0.06], 'String', sprintf('JC = %.4f', JCVolume(1)), 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 
% % v = VideoWriter('EscapeCR3BP_JCVolume_Earth_peri_pro_new.mp4', 'MPEG-4');
% % v.FrameRate = 40;
% % v.Quality = 100;
% % open(v);
% 
% for j = 1:nVolume
%     set(hist3, 'XData', qVolume(1,:,j), 'YData', qVolume(2,:,j), 'CData', colorMap(flagsVolume(j,:)+1,:));
% 
%     set(tit3, 'String', sprintf('JC = %.4f', JCVolume(j)));
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig3));
% end
% 
% % writeVideo(v, getframe(fig3));
% % close(v);

%% Area Analysis
% esc0 = zeros(nVolume, 1);
% esc1 = zeros(nVolume, 1);
% esc2 = zeros(nVolume, 1);
% esc3 = zeros(nVolume, 1);
% esc4 = zeros(nVolume, 1);
% esc5 = zeros(nVolume, 1);
% capture = zeros(nVolume, 1);
% impact = zeros(nVolume, 1);
% parfor j = 1:nVolume
%     esc0(j,1) = length(find(flagsVolume(j,:) == 0));
%     esc1(j,1) = length(find(flagsVolume(j,:) == 1));
%     esc2(j,1) = length(find(flagsVolume(j,:) == 2));
%     esc3(j,1) = length(find(flagsVolume(j,:) == 3));
%     esc4(j,1) = length(find(flagsVolume(j,:) == 4));
%     esc5(j,1) = length(find(flagsVolume(j,:) == 5));
%     capture(j,1) = length(find(flagsVolume(j,:) == 6));
%     impact(j,1) = length(find(flagsVolume(j,:) == 7));
% end
% escape = esc0+esc1+esc2+esc3+esc4+esc5;

% fig4 = figure("Position", [200 100 1200 750]);
% hold on
% plot(JCVolume, 100.*esc0./nSample^2, 'Color', colorMap(1,:), 'DisplayName', "Direct Esc.")
% plot(JCVolume, 100.*esc1./nSample^2, 'Color', colorMap(2,:), 'DisplayName', "Esc. +1")
% plot(JCVolume, 100.*esc2./nSample^2, 'Color', colorMap(3,:), 'DisplayName', "Esc. +2")
% plot(JCVolume, 100.*esc3./nSample^2, 'Color', colorMap(4,:), 'DisplayName', "Esc. +3")
% plot(JCVolume, 100.*esc4./nSample^2, 'Color', colorMap(5,:), 'DisplayName', "Esc. +4")
% plot(JCVolume, 100.*esc5./nSample^2, 'Color', colorMap(6,:), 'DisplayName', "Esc. +$\geq$5")
% plot(JCVolume, 100.*escape./nSample^2, 'w:', 'DisplayName', "Total Esc.")
% % xlim([2.95 3.15])
% xlabel("JC [E-M ndim]", 'Interpreter', 'latex')
% ylabel("Area [\%]", 'Interpreter', 'latex')
% title("Area Comparison", 'Interpreter', 'latex')
% leg4 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax4 = gca;
% ax4.SortMethod = 'childorder';
% % exportgraphics(fig4, 'EscapeCR3BP_4.png', 'BackgroundColor', 'k')

%% Import Assisted Escape Analysis Data
% assistedData = load('../PhDScripts/Output/AssistedEscapeAnalysisCR3BP.mat');
% assistDeltav1s = assistedData.Deltav1s;
% assistDeltav2s = assistedData.Deltav2s;
% assistJCs = assistedData.newJCs;
% totalDeltavs = assistDeltav1s+assistDeltav2s;

%% Assisted Escape Figure
% pointColors = zeros(length(totalDeltavs), 3);
% % DeltavColors = rdbuInvert(1000);
% DeltavColors = rdbu(1000);
% maxDeltav = 20;
% % maxDeltav = 50;
% parfor j = 1:n
%     if isnan(totalDeltavs(j))
%         % pointColors(j,:) = [1, 1, 1];
%         pointColors(j,:) = [0, 0, 0];
%     else
%         pointColors(j,:) = getColor(DeltavColors, totalDeltavs(j)*1000*lstarEM/tstarEM, [-maxDeltav, maxDeltav]);        
%     end
% end
% % DeltavColors = copper(1000);
% % maxDeltav = 250;
% % parfor j = 1:n^2
% %     if isnan(maneuverMetrics(j))
% %         pointColors(j,:) = [1, 1, 1];
% %     else
% %         pointColors(j,:) = getColor(DeltavColors, maneuverMetrics(j)*1000, [0, maxDeltav]);        
% %     end
% % end
% 
% fig12 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xGrid, yGrid, 1.75, pointColors, 'filled', 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter(nan, nan, 1.75, 'k', 'filled', 'DisplayName', "Infeasible")
% % scatter(xPeri, yPeri, 30, 'm', 'filled', 'DisplayName', "Manifold Peris.")
% % scatter(sol1.y(1,1), sol1.y(2,1), 50, 'c', 'filled', 'HandleVisibility', 'off')
% % scatter(sol2.y(1,1), sol2.y(2,1), 50, 'c', 'filled', 'HandleVisibility', 'off')
% % scatter(trajPeriStates(1,:), trajPeriStates(2,:), 50, 'c', 'o', 'filled', 'HandleVisibility', 'off')
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.2 1-muEM+0.2 -0.2 0.2])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.: JC = "+JC, 'Interpreter', 'latex')
% % colormap(rdbuInvert)
% colormap(rdbu)
% cb12 = colorbar;
% clim([-maxDeltav maxDeltav])
% cb12.Ticks = -maxDeltav:10:maxDeltav;
% cb12.TickLabels = [string(-maxDeltav)+"+", string(-(maxDeltav-10):10:maxDeltav-10), string(maxDeltav)+"+"];
% ylabel(cb12, "$\Delta v$ [m/s]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb12.Label.Position = cb12.Label.Position+[-3 21 0];
% % cb12.Label.Position = cb12.Label.Position+[-3 51 0];
% % colormap(copper)
% % cb12 = colorbar;
% % clim([0 maxDeltav])
% % cb12.Ticks = 0:50:maxDeltav;
% % cb12.TickLabels = [0:50:maxDeltav-50, string(maxDeltav)+"+"];
% % ylabel(cb12, "$\Delta v$ Saved [m/s]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% % cb12.Label.Position = cb12.Label.Position+[-3 130 0];
% leg12 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg12.Position = leg12.Position+[0.1 0 0 0];
% drawnow;
% set(leg12.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax12 = gca;
% ax12.SortMethod = 'childorder';
% % exportgraphics(fig12, 'EscapeCR3BP_12.png', 'BackgroundColor', 'w')
% % exportgraphics(fig12, 'EscapeCR3BP_12.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% Test Trajectory
% xSample = 0.0125251;
% ySample = -0.473447;
% idx = find((abs(xGrid-xSample) < 1E-5) & (abs(yGrid-ySample) < 1E-5));
% qOrig = map.q(:,idx);
% disp("Original IC: ["+qOrig(1)+", "+qOrig(2)+", "+qOrig(3)+", "+qOrig(4)+", "+qOrig(5)+", "+qOrig(6)+"]")
% tauOrig = 4*pi;
% solOrig = ode89(odeCR3BPEM, [0 tauOrig], qOrig, odeOpts);
% vOrig = norm(qOrig(4:5));
% vhat = qOrig(4:5)./vOrig;
% qAssist = qOrig;
% Deltav = Deltav1s(idx);
% qAssist(4:5) = (vOrig+Deltav).*vhat;
% disp("Delta-v: "+Deltav*1000*lstarEM/tstarEM+" m/s")
% disp("Assisted IC: ["+qAssist(1)+", "+qAssist(2)+", "+qAssist(3)+", "+qAssist(4)+", "+qAssist(5)+", "+qAssist(6)+"]")
% tauAssist = 4*pi;
% solAssist = ode89(odeCR3BPEM, [0 tauAssist], qAssist, odeOpts);

% fig7 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% scatter3(solOrig.y(1,1), solOrig.y(2,1), solOrig.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% % p71 = plot3WithArrows(solOrig.y(1,:), solOrig.y(2,:), solOrig.y(3,:), 'Color', colorMap(flags(idx)+1,:));
% % set(p71, 'DisplayName', "Original Traj.")
% plot3(solOrig.y(1,:), solOrig.y(2,:), solOrig.y(3,:), 'Color', colorMap(flags(idx)+1,:), 'DisplayName', "Original Traj.")
% % p72 = plot3WithArrows(solAssist.y(1,:), solAssist.y(2,:), solAssist.y(3,:), 'g');
% % set(p72, 'DisplayName', "Assisted Traj.")
% plot3(solAssist.y(1,:), solAssist.y(2,:), solAssist.y(3,:), 'g', 'DisplayName', "Assisted Traj.")
% axis equal
% axis([-1.25 1.25 -1.25 1.25])
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg7 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg7.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax7 = gca;
% ax7.SortMethod = 'childorder';
% % exportgraphics(fig7, 'EscapeCR3BP_7.png','BackgroundColor', 'k')