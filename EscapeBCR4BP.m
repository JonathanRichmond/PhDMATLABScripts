%%% EscapeBCR4BP.jl
%%% Jonathan LeFevre Richmond
%%% C: 19 August 2026
%%% U: 7 December 2026

clear

%% Import Map Data
mapsDataCRBP = load('../PhDScripts/Output/ApseMaps/CR3BP_1_peri_pro_500_3.0663.mat');
mapFieldsCR3BP = fieldnames(mapsDataCRBP);
mapCR3BP = mapsDataCRBP.(mapFieldsCR3BP{1});
flagsCR3BP = mapCR3BP.flags;

mapsData = load('../PhDScripts/Output/ApseMaps/BCR4BP_1_peri_pro_500_3.0663_0.0.mat');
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
thetaS = rad2deg(map.thetaS);
disp(primary+"-centered "+grade+" "+apse+" map: JC = "+JC+" | Sun angle = "+thetaS)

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

m4 = 3.2890055981024733E5;
a4 = 3.888204672248271E2;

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

%% Sun-B1 Data
mstarSB1 = mS+mstarEM;
muSB1 = mstarEM/mstarSB1;
lstarSB1 = lstarEM*a4;
tstarSB1 = sqrt(lstarSB1^3/(gmE+gmm+gmS));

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
% colorMap(9,:) = [0, 0, 0]; % Invalid apse
% colorMap(10,:) = [1, 1, 1]; % ZVC
colorMap(10,:) = [0, 0, 0]; % ZVC
colorMap(9,:) = [1, 1, 1]; % Invalid apse

%% CR3BP Map
% fig0 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xGrid, yGrid, 1.75, colorMap(flagsCR3BP+1,:), 'filled', 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter(nan, nan, 20, colorMap(7,:), 'filled', 'DisplayName', "Capture")
% scatter(nan, nan, 20, colorMap(8,:), 'filled', 'DisplayName', "Impact")
% scatter(nan, nan, 20, colorMap(10,:), 'filled', 'DisplayName', "ZVC")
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
% cb0 = colorbar;
% clim([-0.5 5.5])
% cb0.Ticks = 0:5;
% cb0.TickLabels = [string(0:4), "5+"];
% ylabel(cb0, "Periapses", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% % ylabel(cb0, "Apoapses", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb0.Label.Position = cb0.Label.Position+[-2.3 3.1 0];
% leg0 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg0.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax0 = gca;
% ax0.SortMethod = 'childorder';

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
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.: JC = "+JC+" | $\theta_{S}$ = "+thetaS+"$^{\circ}$", 'Interpreter', 'latex')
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
% % exportgraphics(fig1, 'EscapeBCR4BP_1.png', 'BackgroundColor', 'k')
% % exportgraphics(fig1, 'EscapeBCR4BP_1.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% Difference Colormap
difColorMap(1,:) = [0.267, 0.005, 0.329]; % Robust escape
difColorMap(2,:) = [0.067, 0.541, 0.698]; % Solar-inhibited escape
difColorMap(3,:) = [1, 0.369, 0.227]; % Solar-assisted escape
difColorMap(4,:) = [0.78, 0.72, 0.66]; % Robust capture
% difColorMap(5,:) = [0, 0, 0]; % Invalid apse
% difColorMap(6,:) = [1, 1, 1]; % ZVC
difColorMap(6,:) = [0, 0, 0]; % ZVC
difColorMap(5,:) = [1, 1, 1]; % Invalid apse

%% Difference Map
% flagsDif = flags;
% flagsDif((flags < 6) & (flagsCR3BP < 6)) = 1; % Robust escape
% flagsDif((flags >= 6) & (flagsCR3BP < 6)) = 2; % Solar-inhibited escape
% flagsDif((flags < 6) & (flagsCR3BP >= 6)) = 3; % Solar-assisted escape
% flagsDif((flags >= 6) & (flagsCR3BP >= 6)) = 4; % Robust capture
% flagsDif(flags == 8) = 5; % Invalid apse
% flagsDif(flags == 9) = 6; % ZVC
% 
% fig2 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xGrid, yGrid, 1.75, difColorMap(flagsDif,:), 'filled', 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter(nan, nan, 20, difColorMap(1,:), 'filled', 'DisplayName', "Robust Escape")
% scatter(nan, nan, 20, difColorMap(2,:), 'filled', 'DisplayName', "Solar-Inhibited Escape")
% scatter(nan, nan, 20, difColorMap(3,:), 'filled', 'DisplayName', "Solar-Assisted Escape")
% scatter(nan, nan, 20, difColorMap(4,:), 'filled', 'DisplayName', "Robust Capture/Impact")
% scatter(nan, nan, 20, difColorMap(6,:), 'filled', 'DisplayName', "ZVC")
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% title("Earth-Moon Rot.: JC = "+JC+" | $\theta_{S}$ = "+thetaS+"$^{\circ}$", 'Interpreter', 'latex')
% leg2 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg2.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax2 = gca;
% ax2.SortMethod = 'childorder';
% exportgraphics(fig2, 'EscapeBCR4BP_2.png', 'BackgroundColor', 'k')
% % exportgraphics(fig2, 'EscapeBCR4BP_2.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% Propagators
odeCR3BPEM = @(t,r) ODE_CR3BP(t, r, muEM);
odeCR3BPJCEM = @(t,r) ODE_CR3BP_JC(t, r, muEM, m4, a4, mS, mstarEM);
odeBCR4BPEM = @(t,r) ODE_BCR4BP(t, r, muEM, m4, a4, mS, mstarEM);
odeOpts = odeset('RelTol', 1E-12, 'AbsTol', 1E-12);

%% Test Trajectory
% % xSample = -0.0216433;
% % ySample = 0.502605;
% % idx = find((abs(xGrid-xSample) < 1E-5) & (abs(yGrid-ySample) < 1E-5))
% idx = 120003; % Solar-Assisted Escape

% q = [map.q(:,idx); JC];
% disp("Sample IC: ["+q(1)+", "+q(2)+", "+q(3)+", "+q(4)+", "+q(5)+", "+q(6)+", "+q(7)+"]")
% tau = 8*pi;
% solCR3BP = ode89(odeCR3BPJCEM, [0 tau], q, odeOpts);
% solBCR4BP = ode89(odeBCR4BPEM, [0, tau], q(1:7), odeOpts);
% instJC = zeros(size(solBCR4BP.x));
% for j = 1:length(instJC)
%     instJC(j) = getJC(muEM, solBCR4BP.y(:,j));
% end
% periIndices = find(abs(periapsesIndices-idx) < 1E-5);
% peris = periapses(:,periIndices(1):periIndices(end));
% thetaSdot = sqrt((mS/mstarEM+1)/(a4^3))-1;
% periTimes = peris(7,:)./thetaSdot;
% periJCs = zeros(size(periTimes));
% for j = 1:length(periTimes)
%     periJCs(j) = getJC(muEM, peris(:,j));
% end

% fig4 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% scatter3(solCR3BP.y(1,1), solCR3BP.y(2,1), solCR3BP.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% p41 = plot3WithArrows(solCR3BP.y(1,:), solCR3BP.y(2,:), solCR3BP.y(3,:), 'Color', colorMap(flagsCR3BP(idx)+1,:), 'NumArrows', 5);
% set(p41, 'DisplayName', "CR3BP")
% p42 = plot3WithArrows(solBCR4BP.y(1,:), solBCR4BP.y(2,:), solBCR4BP.y(3,:), 'Color', colorMap(flags(idx)+1,:), 'NumArrows', 10, 'ArrowScale', 0.25);
% set(p42, 'DisplayName', "BCR4BP$")
% scatter3(peris(1,:), peris(2,:), peris(3,:), 50, 'm', 'filled', 'DisplayName', "Periapses")
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.2 1-muEM+0.2 -0.2 0.2])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg4 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg4.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax4 = gca;
% ax4.SortMethod = 'childorder';
% % exportgraphics(fig4, 'EscapeBCR4BP_4.png','BackgroundColor', 'w')

% fig5 = figure("Position", [200 100 1200 750]);
% hold on
% yline(JC, 'k--', 'LineWidth', 1, 'DisplayName', "CR3BP");
% plot(solBCR4BP.x, instJC, 'Color', colorMap(flags(idx)+1,:), 'DisplayName', "Instantaneous")
% plot(solCR3BP.x, solCR3BP.y(8,:), 'c', 'DisplayName', "Estimated")
% xline(2*pi/-thetaSdot, 'k:', 'LineWidth', 1, 'DisplayName', "$\theta_{S}=0$")
% xline(4*pi/-thetaSdot, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off')
% xline(6*pi/-thetaSdot, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off')
% scatter(periTimes, periJCs, 50, 'm', 'filled', 'DisplayName', "Periapses")
% axis([0 25 JC-0.025 JC+0.025])
% xlabel("$\tau$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$C_{J}$", 'Interpreter', 'latex')
% leg5 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax5 = gca;
% ax5.SortMethod = 'childorder';
% % exportgraphics(fig5, 'EscapeBCR4BP_5.png', 'BackgroundColor', 'w')

%% Import Sun Angle Volume Data
volumeFile = 'E:/ApseMapData/BCR4BPthetaVolume_1_peri_pro_500_3.0663.mat';
volumeDataFile = 'BCR4BPthetaVolume_1_peri_pro_500_3.0663_new.mat';

% volumeFields = who('-file', volumeFile);
% nVolume = length(volumeFields);
% sampleData = load(volumeFile, volumeFields{1});
% sampleFields = fieldnames(sampleData);
% sampleMap = sampleData.(sampleFields{1});
% rSample = size(sampleMap.flags, 1);
% cSample = size(sampleMap.flags, 2);
% mixedthetaVolume = zeros(nVolume, 1);
% parfor j = 1:nVolume
%     volumeData = load(volumeFile, volumeFields{j});
%     volumeDataFields = fieldnames(volumeData);
%     volumeMap = volumeData.(volumeDataFields{1});
%     mixedthetaVolume(j, 1) = volumeMap.thetaS;
% end
% [thetaVolume, sortthetaIdx] = sort(mixedthetaVolume, 'ascend');
% clear mixedthetaVolume
% sortedFields = volumeFields(sortthetaIdx);
% countsVolume = zeros(nVolume, rSample, cSample);
% flagsVolume = zeros(nVolume, rSample, cSample);
% qVolume = zeros(7, rSample*cSample, nVolume);
% parfor j = 1:nVolume
%     volumeData = load(volumeFile, sortedFields{j});
%     volumeDataFields = fieldnames(volumeData);
%     volumeMap = volumeData.(volumeDataFields{1});
%     countsVolume(j,:) = reshape(volumeMap.counts, 1, rSample, cSample);
%     flagsVolume(j,:) = reshape(volumeMap.flags, 1, rSample, cSample);
%     qVolume(:,:,j) = volumeMap.q;
% end

%% Save Sun Angle Volume Data
% save(volumeDataFile, "thetaVolume", "countsVolume", "flagsVolume", "qVolume", "-v7.3");

%% Load Sun Angle Volume Data
load(volumeDataFile, "thetaVolume", "flagsVolume", "qVolume");
nVolume = length(thetaVolume);
nSample = size(qVolume, 2);
disp("Successfully loaded volume data from MAT file!")

%% Sun Angle Sweep
% xSample = -0.0360721;
% ySample = 0.300601;
% idx = find((abs(xGrid-xSample) < 1E-5) & (abs(yGrid-ySample) < 1E-5))
% idx = 64234; % Robust escape
% idx = 63776; % Robust capture
% idx = 63781; % Solar-assisted escape
% idx = 63336; % Solar-inhibited escape
% idx = 20044; % Direct solar-assisted escape
% idx = 22817; % Direct solar-inhibited escape
idx = 97725; % 5+ solar-assisted escape

q = map.q(:,idx);
tau = 12*pi;
tspan = linspace(0, tau, tau*200/pi+1);
solCR3BP = ode89(odeCR3BPEM, tspan, q(1:6), odeOpts);

qI_CR3BP = rotToP1Inert(muEM, solCR3BP.x', solCR3BP.y');
r_CR3BP = qI_CR3BP(:,1:3).*lstarEM;
v_CR3BP = qI_CR3BP(:,4:6).*lstarEM./tstarEM;
a_osc_CR3BP = zeros(length(solCR3BP.x),1);
e_osc_CR3BP = zeros(length(solCR3BP.x),1);
omega_osc_CR3BP = zeros(length(solCR3BP.x),1);
P_osc_CR3BP = zeros(length(solCR3BP.x),1);
parfor j = 1:length(solCR3BP.x)
    r = r_CR3BP(j,:);
    v = v_CR3BP(j,:);
    h = cross(r, v);
    l = norm(h);
    e = cross(v, h)./gmE-r./(norm(r));
    a = l^2/(gmE*(1-norm(e)^2));
    a_osc_CR3BP(j) = a;
    e_osc_CR3BP(j) = norm(e);
    omega_osc_CR3BP(j) = atan2(e(2), e(1));
    P_osc_CR3BP(j) = 2*pi/sqrt(gmE/abs(a)^3);
end

% qsBCR4BP = zeros(length(tspan), 7, nVolume);
% parfor j = 1:nVolume
%     q0 = [q(1:6); thetaVolume(j)];
%     [~, qsBCR4BP(:,:,j)] = ode89(odeBCR4BPEM, tspan, q0, odeOpts);
% end
% escapeMask = (flagsVolume(:,idx) < 5);
% qsEscape = qsBCR4BP(:,:,escapeMask);
% qsCapture = qsBCR4BP(:,:,~escapeMask);
% maskVolume = thetaVolume(escapeMask);
theta0 = 7*pi/8;
solBCR4BP = ode89(odeBCR4BPEM, tspan, [q(1:6); theta0], odeOpts);
% theta02 = 7*pi/8;
% solBCR4BP2 = ode89(odeBCR4BPEM, tspan, [q(1:6); theta02], odeOpts);

qI_BCR4BP = rotToP1Inert(muEM, solBCR4BP.x', solBCR4BP.y(1:6,:)');
r_BCR4BP = qI_BCR4BP(:,1:3).*lstarEM;
v_BCR4BP = qI_BCR4BP(:,4:6).*lstarEM./tstarEM;
a_osc_BCR4BP = zeros(length(solBCR4BP.x),1);
e_osc_BCR4BP = zeros(length(solBCR4BP.x),1);
P_osc_BCR4BP = zeros(length(solBCR4BP.x),1);
parfor j = 1:length(solBCR4BP.x)
    r = r_BCR4BP(j,:);
    v = v_BCR4BP(j,:);
    h = cross(r, v);
    l = norm(h);
    e = cross(v, h)./gmE-r./(norm(r));
    a = l^2/(gmE*(1-norm(e)^2));
    a_osc_BCR4BP(j) = a;
    e_osc_BCR4BP(j) = norm(e);
    P_osc_BCR4BP(j) = 2*pi/sqrt(gmE/abs(a)^3);
end

thetaSdot = sqrt((mS/mstarEM+1)/(a4^3))-1;
n_S = thetaSdot+1
n = sqrt(gmE/a_osc_CR3BP(1)^3)*tstarEM;
delta = (n_S^2/n)*sqrt(1-e_osc_CR3BP(1)^2);
wdot3 = -n_S;
wdot4Range = -n_S+delta.*[-3, 9/2];
omega_0 = omega_osc_CR3BP(1)*180/pi
wdot4 = -n_S+delta*(1+5*cos(2*omega_0*pi/180));
Deltaomega3 = wdot3*180/pi*P_osc_CR3BP(1)/tstarEM
Deltaomega4 = wdot4*180/pi*P_osc_BCR4BP(1)/tstarEM

% fig9 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% scatter3(solCR3BP.y(1,1), solCR3BP.y(2,1), solCR3BP.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% % for j = 1:size(qsCapture, 3)
% %     plot3(qsCapture(:,1,j), qsCapture(:,2,j), qsCapture(:,3,j), 'Color', 0.8*[1 1 1], 'LineWidth', 0.5, 'HandleVisibility', 'off')
% % end
% % for j = 1:size(qsEscape, 3)
% %     plot3(qsEscape(:,1,j), qsEscape(:,2,j), qsEscape(:,3,j), 'Color', angleColor(wrapTo2Pi(maskVolume(j))), 'LineWidth', 0.5, 'HandleVisibility', 'off')
% % end
% plot3(solBCR4BP.y(1,:), solBCR4BP.y(2,:), solBCR4BP.y(3,:), 'DisplayName', 'BCR4BP')
% p91 = plot3WithArrows(solCR3BP.y(1,:), solCR3BP.y(2,:), solCR3BP.y(3,:), 'k--', 'LineWidth', 0.5, 'NumArrows', 7, 'ArrowScale', 0.5);
% set(p91, 'DisplayName', "CR3BP");
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.2 1-muEM+0.2 -0.2 0.2])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.", 'Interpreter', 'latex')
% colormap(phasemap)
% cb9 = colorbar;
% clim([0 360])
% cb9.Ticks = 0:90:360;
% ylabel(cb9, "$\theta_{S_{0}}$ [deg]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb9.Label.Position = cb9.Label.Position+[-2.8 185 0];
% leg9 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg9.Position = leg9.Position+[0.07 0 0 0];
% drawnow;
% set(leg9.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax9 = gca;
% ax9.SortMethod = 'childorder';
% % exportgraphics(fig9, 'EscapeBCR4BP_9.png','BackgroundColor', 'w')

% fig12 = figure("Position", [200 100 1200 750]);
% hold on
% plot(solCR3BP.x'.*tstarEM/3600/24, e_osc_CR3BP, 'DisplayName', "CR3BP")
% plot(solBCR4BP.x.*tstarEM/3600/24, e_osc_BCR4BP, 'DisplayName', "BCR4BP")
% xlabel("$t$ [d]", 'Interpreter', 'latex')
% % ylabel("$a$ [km]", 'Interpreter', 'latex')
% ylabel("$e$", 'Interpreter', 'latex')
% title("Osculating Elements", 'Interpreter', 'latex')
% leg12 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% set(gca, 'Color', 'k');
% view(2)
% hold off
% ax12 = gca;
% ax12.SortMethod = 'childorder';
% % exportgraphics(fig12, 'EscapeBCR4BP_12.png', 'BackgroundColor', 'k')

% fig14 = figure("Position", [200 100 1200 750]);
% hold on
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% scatter3(a1EM, 0, 0, 20, 'r', 'filled', 'd', 'DisplayName', "EM $L_{1}$")
% scatter3(a2EM, 0, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "EM $L_{2}$")
% scatter3(solCR3BP.y(1,1), solCR3BP.y(2,1), solCR3BP.y(3,1), 50, 'g', 'filled', 'DisplayName', "Start")
% p141 = plot3WithArrows(solCR3BP.y(1,:), solCR3BP.y(2,:), solCR3BP.y(3,:), 'Color', colorMap(flagsCR3BP(idx)+1,:), 'NumArrows', 7);
% set(p141, 'DisplayName', "CR3BP");
% p142 = plot3WithArrows(solBCR4BP.y(1,:), solBCR4BP.y(2,:), solBCR4BP.y(3,:), 'c', 'NumArrows', 7);
% set(p142, 'DisplayName', "BCR4BP Cap.");
% p143 = plot3WithArrows(solBCR4BP2.y(1,:), solBCR4BP2.y(2,:), solBCR4BP2.y(3,:), 'm', 'NumArrows', 8, 'ArrowScale', 0.3);
% set(p143, 'DisplayName', "BCR4BP Esc.");
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.2 1-muEM+0.2 -0.2 0.2])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% grid on
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.", 'Interpreter', 'latex')
% leg14 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% drawnow;
% set(leg14.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax14 = gca;
% ax14.SortMethod = 'childorder';
% % exportgraphics(fig14, 'EscapeBCR4BP_14.png','BackgroundColor', 'w')

qCR3BP4 = deval(solCR3BP, solBCR4BP.x);
[~, qCR3BPSB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, solCR3BP.x, [qCR3BP4; solBCR4BP.y(7,:)]');
[~, qBCR4BPSB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, solBCR4BP.x, solBCR4BP.y');
% [~, qBCR4BP2SB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, solBCR4BP2.x, solBCR4BP2.y');

fig15 = figure("Position", [200 100 1200 750]);
hold on
scatter3(1-muSB1, 0, 0, 20, 'b', 'filled', 'DisplayName', "$B_{1}$")
p151 = plot3WithArrows(1-muSB1+lstarEM/lstarSB1.*cos(0:0.01:2*pi), lstarEM/lstarSB1.*sin(0:0.01:2*pi), zeros(size(0:0.01:2*pi)), 'w:', 'NumArrows', 2, 'ArrowScale', 0.75);
set(p151, 'DisplayName', "Lunar Orbit");
p152 = plot3WithArrows(qBCR4BPSB1(:,1), qBCR4BPSB1(:,2), qBCR4BPSB1(:,3), 'c', 'NumArrows', 7, 'ArrowScale', 0.25);
set(p152, 'DisplayName', "BCR4BP");
% p153 = plot3WithArrows(qBCR4BP2SB1(:,1), qBCR4BP2SB1(:,2), qBCR4BP2SB1(:,3), 'm', 'NumArrows', 8, 'ArrowScale', 0.5);
% set(p153, 'DisplayName', "BCR4BP Esc.");
p154 = plot3WithArrows(qCR3BPSB1(:,1), qCR3BPSB1(:,2), qCR3BPSB1(:,3), 'g', 'NumArrows', 7, 'ArrowScale', 0.5);
set(p154, 'DisplayName', "CR3BP");
axis equal
axis([0.997 1.003 -0.003 0.003])
ax15 = gca;
x_limits = ax15.XLim;
y_limits = ax15.YLim;
x_mid = mean(x_limits);
y_mid = mean(y_limits);
x_offset = 0.8 * (x_limits(2) - x_mid);
y_offset = 0.8 * (y_limits(2) - y_mid);
quadrants = {
    'I',   x_mid + x_offset, y_mid + y_offset;  % Top-Right
    'II',  x_mid - x_offset, y_mid + y_offset;  % Top-Left
    'III', x_mid - x_offset, y_mid - y_offset;  % Bottom-Left
    'IV',  x_mid + x_offset, y_mid - y_offset   % Bottom-Right
    };
faintColor = [0.4, 0.4, 0.4];
for i = 1:size(quadrants, 1)
    text(quadrants{i,2}, quadrants{i,3}, quadrants{i,1}, ...
        'Color', faintColor, ...
        'FontSize', 20, ...
        'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'Parent', ax15);
end
% axis([0.99 1.004 -0.004 0.01])
grid on
xlabel("$x$ [S-$B_{1}$ ndim]", 'Interpreter', 'latex')
ylabel("$y$ [S-$B_{1}$ ndim]", 'Interpreter', 'latex')
title("Sun-$B_{1}$ Rot.", 'Interpreter', 'latex')
leg15 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
set(gca, 'Color', 'k');
view(2)
hold off
ax15.SortMethod = 'childorder';
% exportgraphics(fig15, 'EscapeBCR4BP_15.png','BackgroundColor', 'w')

%% Trajectory Animation
% tInterp = [0:(0.05*3600*24/tstarEM):tau, tau];
% 
% qBCR4BP = deval(solBCR4BP, tInterp);
% [tInterpSB1, qBCR4BPSB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, tInterp, qBCR4BP'); 
% [~, qEarthSB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, tInterp, [ones(length(tInterp), 1)*[-muEM, zeros(1, 5)], qBCR4BP(7,:)']);
% [~, qMoonSB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, tInterp, [ones(length(tInterp), 1)*[1-muEM, zeros(1, 5)], qBCR4BP(7,:)']);
% 
% instJC = zeros(1,length(tInterp));
% instJCSB1 = zeros(1,length(tInterp));
% for j = 1:length(tInterp)
%     instJC(j) = getJC(muEM, qBCR4BP(1:6,j));
%     instJCSB1(j) = getJC(muSB1, qBCR4BPSB1(j,1:6));
% end
% 
% xGrid = linspace(-1.25, 1.25, 500);
% yGrid = linspace(-1.25, 1.25, 500);
% [xq, yq] = meshgrid(xGrid, yGrid);
% r_13 = sqrt((xq+muEM).^2+yq.^2);
% r_23 = sqrt((xq-1+muEM).^2+yq.^2);
% Us = (1-muEM)./r_13+muEM./r_23+(1/2).*(xq.^2+yq.^2);
% JCs = 2.*Us;
% 
% xGridSB1 = linspace(0.95, 1.05, 500);
% yGridSB1 = linspace(-0.05, 0.05, 500);
% [xqSB1, yqSB1] = meshgrid(xGridSB1, yGridSB1);
% rSB1_13 = sqrt((xqSB1+muSB1).^2+yqSB1.^2);
% rSB1_23 = sqrt((xqSB1-1+muSB1).^2+yqSB1.^2);
% USB1s = (1-muSB1)./rSB1_13+muSB1./rSB1_23+(1/2).*(xqSB1.^2+yqSB1.^2);
% JCSB1s = 2.*USB1s;
% 
% fig11 = figure('Position', [100 100 1500 750]);
% 
% ax11EM = axes('Position', [0.08 0.15 0.4 0.7]);
% ax11SB1 = axes('Position', [0.5 0.48 0.43 0.43]);
% ax11H = axes('Position', [0.55 0.11 0.33 0.22]);
% cartAxes = [ax11EM, ax11SB1];
% allAxes = [cartAxes, ax11H];
% for a = cartAxes
%     axis(a, 'equal')
% end
% for a = allAxes
%     grid(a, 'on');
%     hold(a, 'on');
%     set(a, 'SortMethod', 'childorder');
% end
% 
% xlabel(ax11EM, "$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel(ax11EM, "$y$ [E-M ndim]", 'Interpreter', 'latex')
% title(ax11EM, "Earth-Moon Rot.", 'Interpreter', 'latex')
% view(ax11EM, 2)
% xlabel(ax11SB1, "$X$ [S-$B_{1}$ ndim]", 'Interpreter', 'latex')
% ylabel(ax11SB1, "$Y$ [S-$B_{1}$ ndim]", 'Interpreter', 'latex')
% title(ax11SB1, "Sun-$B_{1}$ Rot.", 'Interpreter', 'latex')
% view(ax11SB1, 2)
% xlabel(ax11H, "$\tau$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel(ax11H, "JC [E-M ndim]", 'Interpreter', 'latex')
% title(ax11H, "JC Variation", 'Interpreter', 'latex')
% view(ax11H, 2)
% 
% xlim(ax11EM, [-1.25 1.25])
% ylim(ax11EM, [-1.25 1.25])
% 
% xlim(ax11SB1, [0.99 1.01])
% ylim(ax11SB1, [-0.01 0.01])
% x_limits = ax11SB1.XLim;
% y_limits = ax11SB1.YLim;
% x_mid = mean(x_limits);
% y_mid = mean(y_limits);
% x_offset = 0.8 * (x_limits(2) - x_mid);
% y_offset = 0.8 * (y_limits(2) - y_mid);
% quadrants = {
%     'I',   x_mid + x_offset, y_mid + y_offset;  % Top-Right
%     'II',  x_mid - x_offset, y_mid + y_offset;  % Top-Left
%     'III', x_mid - x_offset, y_mid - y_offset;  % Bottom-Left
%     'IV',  x_mid + x_offset, y_mid - y_offset   % Bottom-Right
%     };
% faintColor = [0.4, 0.4, 0.4];
% for i = 1:size(quadrants, 1)
%     text(quadrants{i,2}, quadrants{i,3}, quadrants{i,1}, ...
%         'Color', faintColor, ...
%         'FontSize', 20, ...
%         'FontWeight', 'bold', ...
%         'HorizontalAlignment', 'center', ...
%         'VerticalAlignment', 'middle', ...
%         'Parent', ax11SB1);
% end
% 
% xlim(ax11H, [0 tInterp(end)])
% ylim(ax11H, [3.02 3.08])
% 
% [Earth_EM, ~, ~, ~] = plot3DBodyVid(ax11EM, "Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth_EM, 'DisplayName', "Earth")
% [Moon_EM, ~, ~, ~] = plot3DBodyVid(ax11EM, "Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon_EM, 'DisplayName', 'Moon')
% L1 = scatter(ax11EM, a1EM, 0, 20, 'r', 'filled', 'd', 'DisplayName', "E-M $L_{1}$");
% L2 = scatter(ax11EM, a2EM, 0, 20, [1 0.5 0], 'filled', 'd', 'DisplayName', "E-M $L_{2}$");
% traj_CR3BP_EM = plot(ax11EM, solCR3BP.y(1,:), solCR3BP.y(2,:), 'Color', [1 1 1 0.5], 'LineWidth', 0.5, 'DisplayName', 'CR3BP');
% q0 = scatter(ax11EM, q(1), q(2), 20, 'g', 'filled', 'DisplayName', "IC");
% 
% traj_Moon = plot(ax11SB1, qMoonSB1(:,1), qMoonSB1(:,2), 'w:', 'LineWidth', 0.5);
% 
% JC_CR3BP = yline(ax11H, JC, 'w--', 'DisplayName', "JC");
% 
% hist_BCR4BP_EM = plot(ax11EM, NaN, NaN, 'Color', [1 1 1 0.7], 'LineWidth', 1.5, 'DisplayName', "BCR4BP");
% tail_BCR4BP_EM = plot(ax11EM, NaN, NaN, 'b', 'LineWidth', 2.5, 'HandleVisibility', 'off');
% [~, ZVCEM] = contour(ax11EM, xq, yq, JCs, 'w', 'LineWidth', 1, 'DisplayName', "E-M ZVC");
% arrow = quiver(ax11EM, ax11EM.XLim(1)+0.075*diff(ax11EM.XLim), ax11EM.YLim(2)-0.075*diff(ax11EM.YLim), NaN, NaN, 0, 'filled', 'y', 'LineWidth', 2.5, 'MaxHeadSize', 0.6);
% 
% hist_BCR4BP_SB1 = plot(ax11SB1, NaN, NaN, 'b', 'HandleVisibility', 'off');
% [EarthSB1, sx_E, sy_E, sz_E] = plot3DBodyVid(ax11SB1, "Earth", RE/lstarSB1, [0, 0, 0]);
% set(EarthSB1, 'DisplayName', "Earth")
% [MoonSB1, sx_m, sy_m, sz_m] = plot3DBodyVid(ax11SB1, "Moon", 5*Rm/lstarSB1, [0, 0, 0]);
% set(MoonSB1, 'DisplayName', "Moon (x5)")
% [~, ZVCSB1] = contour(ax11SB1, xqSB1, yqSB1, JCSB1s, 'w', 'LineWidth', 1, 'DisplayName', "S-$B_{1}$ ZVC");
% 
% hist_JC = plot(ax11H, NaN, NaN, 'b', 'HandleVisibility', 'off');
% 
% mark_EM = scatter(ax11EM, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% 
% mark_SB1 = scatter(ax11SB1, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% 
% mark_JC = scatter(ax11H, NaN, NaN, 50, 'b', 'filled', 'HandleVisibility', 'off');
% 
% tit11 = annotation(fig11, 'textbox', [0.182 0.93 0.2 0.06], 'String', 'Elapsed Time: 0 d.', 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 
% % v = VideoWriter('EscapeBCR4BP_traj.mp4', 'MPEG-4');
% % v.FrameRate = 10;
% % v.Quality = 100;
% % open(v);
% 
% step = 10;
% tail = 80;
% for j = [1:step:length(tInterp), length(tInterp)]
%     t = tInterp(j);
%     i0 = max(1, j-tail);
% 
%     set(hist_BCR4BP_EM, 'XData', qBCR4BP(1,1:j), 'YData', qBCR4BP(2,1:j))
%     set(tail_BCR4BP_EM, 'XData', qBCR4BP(1,i0:j), 'YData', qBCR4BP(2,i0:j))
%     set(mark_EM, 'XData', qBCR4BP(1,j), 'YData', qBCR4BP(2,j))
%     set(ZVCEM, 'LevelList', [instJC(j), instJC(j)])
%     set(arrow, 'UData', 0.18*cos(qBCR4BP(7,j)), 'VData', 0.18*sin(qBCR4BP(7,j)))
% 
%     set(hist_BCR4BP_SB1, 'XData', qBCR4BPSB1(1:j,1), 'YData', qBCR4BPSB1(1:j,2))
%     set(mark_SB1, 'XData', qBCR4BPSB1(j,1), 'YData', qBCR4BPSB1(j,2))
%     set(EarthSB1, 'XData', sx_E+qEarthSB1(j,1), 'YData', sy_E+qEarthSB1(j,2))
%     set(MoonSB1, 'XData', sx_m+qMoonSB1(j,1), 'YData', sy_m+qMoonSB1(j,2));
%     set(ZVCSB1, 'LevelList', [instJCSB1(j), instJCSB1(j)])
% 
%     set(hist_JC, 'XData', tInterp(1:j), 'YData', instJC(1:j))
%     set(mark_JC, 'XData', tInterp(j), 'YData', instJC(j))
% 
%     set(tit11, 'String', sprintf('Elapsed Time: %.0f d.', t*tstarEM/3600/24))
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig11));
% end
% 
% % writeVideo(v, getframe(fig11));
% % close(v);

%% Sun Angle Volume
% xVolume = squeeze(qVolume(1,:,:))';
% yVolume = squeeze(qVolume(2,:,:))';
% lobe = 0;
% lobeMask = (flagsVolume == lobe);
% xMask = (xVolume < 0.9);
% [row, col] = find(lobeMask & xMask);
% xFilt = xVolume(lobeMask & xMask);
% yFilt = yVolume(lobeMask & xMask);
% zFilt = thetaVolume(row).*180./pi;
% 
% % fig8 = figure("Position", [200 100 1200 750]);
% % hold on
% % % scatter3(xFilt, yFilt, zFilt, 1.75, colorMap(lobe+1,:), 'filled', 'HandleVisibility', 'off')
% % scatter3(xFilt, yFilt, zFilt, 1.75, zFilt, 'filled', 'HandleVisibility', 'off')
% % scatter3(xFilt, yFilt, -100*ones(size(xFilt)), 1.75, 0.5*ones(1,3), 'filled', 'HandleVisibility', 'off')
% % xlim([-1 1.1])
% % ylim([-1 1])
% % d8 = daspect;
% % daspect([1, 1, d8(3)])
% % xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% % ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % zlabel("$\theta_{S}$ [deg]", 'Interpreter', 'latex')
% % title("$\theta_{S}$ Volume: JC = "+JC, 'Interpreter', 'latex')
% % colormap(phasemap)
% % cb8 = colorbar;
% % clim([0 360])
% % cb8.Ticks = 0:90:360;
% % ylabel(cb8, "$\theta_{S}$ [deg]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% % cb8.Label.Position = cb8.Label.Position+[-3 185 0];
% % % leg8 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% % % drawnow;
% % % set(leg8.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% % grid on
% % set(gca, 'Color', 'k');
% % view(3)
% % % view([-1 1 1])
% % % view([1 1 1])
% % % view([1 -1 1])
% % hold off
% % ax8 = gca;
% % % ax8.SortMethod = 'childorder';
% % % exportgraphics(fig8, 'EscapeBCR4BP_8.png', 'BackgroundColor', 'k')
% % % exportgraphics(fig8, 'EscapeBCR4BP_8.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')
% 
% X = xVolume(1,:);
% Y = yVolume(1,:);
% limit = 308/2;
% thetaGrid = repmat(thetaVolume((limit-89):limit).*180./pi, 1, size(flagsVolume, 2));
% thetaMask = nan(size(flagsVolume((limit-89):limit,:)));
% thetaMask(flagsVolume((limit-89):limit,:) == lobe) = thetaGrid(flagsVolume((limit-89):limit,:) == lobe);
% maxtheta = max(thetaMask, [], 1);
% validIdx = ~isnan(maxtheta) & (X < 0.9);
% xClean = X(validIdx);
% yClean = Y(validIdx);
% zClean = maxtheta(validIdx);
% xGrid = linspace(-1.2, 1.2, 500);
% yGrid = linspace(-1.2, 1.2, 500);
% d = xGrid(2)-xGrid(1);
% thetaMat = nan(500, 500);
% colIdx = round((xClean-xGrid(1))/d)+1;
% rowIdx = round((yClean-yGrid(1))/d)+1;
% linearIdx = sub2ind(size(thetaMat), rowIdx, colIdx);
% thetaMat(linearIdx) = zClean;
% 
% fig10 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xClean, yClean, 1.75, zClean, 'filled', 'HandleVisibility', 'off')
% contour(xGrid, yGrid, thetaMat, 5, 'LineColor', 0.3*ones(3,1), 'HandleVisibility', 'off')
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
% colormap(phasemap)
% cb10 = colorbar;
% clim([0 360])
% cb10.Ticks = 0:90:360;
% ylabel(cb10, "$\theta_{S}$ [deg]", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb10.Label.Position = cb10.Label.Position+[-3 185 0];
% leg10 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg10.Position = leg10.Position+[0.07 0 0 0];
% drawnow;
% set(leg10.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax10 = gca;
% ax10.SortMethod = 'childorder';
% % exportgraphics(fig10, 'EscapeBCR4BP_10.png', 'BackgroundColor', 'w')
% % exportgraphics(fig10, 'EscapeBCR4BP_10.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

%% Sun Angle Animation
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
% [Earth, ~, ~, ~] = plot3DBodyVid(ax3, "Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% [Moon, ~, ~, ~] = plot3DBodyVid(ax3, "Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% 
% scatSize = 1.75;
% % scatSize = 7.5;
% hist3 = scatter(NaN(1, nSample), NaN(1, nSample), scatSize, repmat(colorMap(7,:), nSample, 1), 'filled', 'HandleVisibility', 'off');
% 
% xlim(ax3, [-1.25 1.25])
% ylim(ax3, [-1.25 1.25])
% % xlim(ax3, [1-muEM-0.3 1-muEM+0.3])
% % ylim(ax3, [-0.3 0.3])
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
% tit3 = annotation(fig3, 'textbox', [0.4 0.93 0.2 0.06], 'String', "$\theta_{S}="+rad2deg(thetaVolume(1))+"^{\circ}$", 'FontName', 'Times New Roman', 'FontSize', 18, 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Interpreter', 'latex');
% 
% % v = VideoWriter('EscapeBCR4BP_thetaVolume_Earth_peri_pro.mp4', 'MPEG-4');
% % v.FrameRate = 40;
% % v.Quality = 100;
% % open(v);
% 
% for j = 1:nVolume
%     set(hist3, 'XData', qVolume(1,:,j), 'YData', qVolume(2,:,j), 'CData', colorMap(flagsVolume(j,:)+1,:));
% 
%     set(tit3, 'String', "$\theta_{S}="+rad2deg(thetaVolume(j))+"^{\circ}$");
% 
%     drawnow limitrate;
%     pause(0.1)
%     % writeVideo(v, getframe(fig3));
% end
% 
% % writeVideo(v, getframe(fig3));
% % close(v);

%% Full Range Difference Map
% inhibited = sum(flagsVolume >= 6, 1)/nVolume;
% assisted = sum(flagsVolume < 6, 1)/nVolume;
% 
% flagsDifFull = flagsCR3BP;
% flagsDifFull(all(flagsVolume < 6, 1).' & (flagsCR3BP < 6)) = 1; % Robust escape
% flagsDifFull(any(flagsVolume >= 6, 1).' & (flagsCR3BP < 6)) = 2; % Solar-inhibited escape
% flagsDifFull(any(flagsVolume < 6, 1).' & (flagsCR3BP >= 6)) = 3; % Solar-assisted escape
% flagsDifFull(all(flagsVolume >= 6, 1).' & (flagsCR3BP >= 6)) = 4; % Robust capture
% flagsDifFull(flagsCR3BP == 8) = 5; % Invalid apse
% flagsDifFull(flagsCR3BP == 9) = 6; % ZVC
% 
% % threshold = 0.2;
% % flagsDifFull = flagsCR3BP;
% % flagsDifFull((inhibited < threshold).' & (flagsCR3BP < 6)) = 1; % Robust escape
% % flagsDifFull((inhibited >= threshold).' & (flagsCR3BP < 6)) = 2; % Solar-inhibited escape
% % flagsDifFull((assisted >= threshold).' & (flagsCR3BP >= 6)) = 3; % Solar-assisted escape
% % flagsDifFull((assisted < threshold).' & (flagsCR3BP >= 6)) = 4; % Robust capture
% % flagsDifFull(flagsCR3BP == 8) = 5; % Invalid apse
% % flagsDifFull(flagsCR3BP == 9) = 6; % ZVC
% 
% % flagsDifFull = flagsCR3BP;
% % flagsDifFull(all(flagsVolume < 6, 1).' & (flagsCR3BP < 6)) = 2; % Robust escape
% % flagsDifFull(any(flagsVolume >= 6, 1).' & (flagsCR3BP < 6)) = 2; % Solar-inhibited escape
% % flagsDifFull(any(flagsVolume < 6, 1).' & (flagsCR3BP >= 6)) = 2; % Solar-assisted escape
% % flagsDifFull(all(flagsVolume >= 6, 1).' & (flagsCR3BP >= 6)) = 4; % Robust capture
% % flagsDifFull(flagsCR3BP == 8) = 5; % Invalid apse
% % flagsDifFull(flagsCR3BP == 9) = 6; % ZVC

% colors = difColorMap(flagsDifFull,:);
% assisted(flagsDifFull >= 4) = 1;
% intensity = 0.3+0.7*assisted';
% colors = colors.*intensity;
% intensityScale = linspace(0.3, 1.0, 256)';
% intensityMap = difColorMap(2,:).*intensityScale;

% xVolume = squeeze(qVolume(1,:,:))';
% yVolume = squeeze(qVolume(2,:,:))';
% xClean = xVolume(1,:);
% yClean = yVolume(1,:);
% zClean = assisted;
% xq = linspace(-1.2, 1.2, 500);
% yq = linspace(-1.2, 1.2, 500);
% d = xq(2)-xq(1);
% assistedMat = nan(500, 500);
% colIdx = round((xClean-xq(1))/d)+1;
% rowIdx = round((yClean-yq(1))/d)+1;
% linearIdx = sub2ind(size(assistedMat), rowIdx, colIdx);
% assistedMat(linearIdx) = zClean;

% fig6 = figure("Position", [200 100 1200 750]);
% hold on
% scatter(xGrid, yGrid, 1.75, colors, 'filled', 'HandleVisibility', 'off')
% contour(xq, yq, assistedMat, [0.7, 0.5, 0.3], 'LineColor', 0.7.*ones(1,3), 'HandleVisibility', 'off')
% Earth = plot3DBody("Earth", RE/lstarEM, [-muEM, 0, 0]);
% set(Earth, 'DisplayName', "Earth")
% Moon = plot3DBody("Moon", Rm/lstarEM, [1-muEM, 0, 0]);
% set(Moon, 'DisplayName', "Moon")
% % scatter(nan, nan, 20, difColorMap(1,:), 'filled', 'DisplayName', "Robust Escape")
% % scatter(nan, nan, 20, difColorMap(2,:), 'filled', 'DisplayName', "Solar-Inhibited Escape")
% % scatter(nan, nan, 20, difColorMap(3,:), 'filled', 'DisplayName', "Solar-Assisted Escape")
% % scatter(nan, nan, 20, difColorMap(4,:), 'filled', 'DisplayName', "Robust Capture/Impact")
% scatter(nan, nan, 20, difColorMap(2,:), 'filled', 'DisplayName', "Escape")
% scatter(nan, nan, 20, difColorMap(4,:), 'filled', 'DisplayName', "Capture/Impact")
% scatter(nan, nan, 20, difColorMap(6,:), 'filled', 'DisplayName', "ZVC")
% % dummy6 = scatter(nan, nan, 1, nan, 'filled', 'HandleVisibility', 'off');
% axis equal
% if primary == "Moon"
%     axis([1-muEM-0.3 1-muEM+0.3 -0.3 0.3])
% else
%     axis([-1.25 1.25 -1.25 1.25])
% end
% xlabel("$x$ [E-M ndim]", 'Interpreter', 'latex')
% ylabel("$y$ [E-M ndim]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.: JC = "+JC+" Difference Map", 'Interpreter', 'latex')
% colormap(intensityMap)
% cb6 = colorbar;
% clim([0, 1])
% cb6.TickLabels = 0:10:100;
% ylabel(cb6, "Escape \%", 'Interpreter', 'latex', 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb6.Label.Position = cb6.Label.Position+[-2.2 0.52 0];
% leg6 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% leg6.Position = leg6.Position+[0.1 0 0 0];
% drawnow;
% set(leg6.EntryContainer.NodeChildren(end).Icon.Transform.Children.Children, 'ColorData', uint8([25; 25; 85; 255]))
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax6 = gca;
% ax6.SortMethod = 'childorder';
% % exportgraphics(fig6, 'EscapeBCR4BP_6.png', 'BackgroundColor', 'w')
% % exportgraphics(fig6, 'EscapeBCR4BP_6.pdf', 'BackgroundColor', 'w', 'ContentType', 'vector')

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
% escCR3BP = length(find(flagsCR3BP < 6));
% escCR3BP0 = length(find(flagsCR3BP == 0));
% escRobust = length(find(flagsDifFull == 2));
% escBCR4BP = length(find(flagsDifFull < 4));

% fig7 = figure("Position", [200 100 1200 750]);
% hold on
% yline(100*escCR3BP/nSample, 'c--', 'LineWidth', 2, 'DisplayName', "CR3BP")
% yline(100*escCR3BP0/nSample, 'm--', 'LineWidth', 2, 'DisplayName', "CR3BP Direct")
% plot(thetaVolume.*180./pi, 100.*escape./nSample, 'c', 'DisplayName', "BCR4BP")
% plot(thetaVolume.*180./pi, 100.*esc0./nSample, 'm', 'DisplayName', "BCR4BP Direct")
% yline(100*escRobust/nSample, ':', 'Color', [0.267, 0.005, 0.329], 'LineWidth', 2, 'DisplayName', "Robust")
% % yline(100*escBCR4BP/nSample, 'g:', 'LineWidth', 2, 'DisplayName', "BCR4BP Feas. Esc.")
% xline(170, 'k:', 'LineWidth', 1, 'DisplayName', "Favorable Window")
% xline(280, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off')
% axis([0 360 0 14])
% xlabel("$\theta_{S}$ [deg]", 'Interpreter', 'latex')
% ylabel("Escape Area [\%]", 'Interpreter', 'latex')
% % title("Earth-Moon Rot.: JC = "+JC, 'Interpreter', 'latex')
% leg7 = legend('Location', 'bestoutside', 'Interpreter', 'latex');
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax7 = gca;
% ax7.SortMethod = 'childorder';
% % exportgraphics(fig7, 'EscapeBCR4BP_7.png', 'BackgroundColor', 'w')

% invFlagsVolume = flagsVolume';
% escIndices = find(invFlagsVolume < 6);
% qEsc = qVolume(:,escIndices);
% [~, qEscSB1] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, zeros(1, length(escIndices)), qEsc');
% phiEsc = atan2(qEscSB1(:,2), qEscSB1(:,1)-(1-muSB1));
% flagsEsc = invFlagsVolume(escIndices);
% 
% numBins = 36;
% binEdges = linspace(-pi, pi, numBins+1);
% uniqueFlags = 0:5;
% counts = zeros(length(uniqueFlags), numBins);
% for j = 1:length(uniqueFlags)
%     idx = (flagsEsc == uniqueFlags(j));
%     counts(j,:) = histcounts(phiEsc(idx), binEdges);
% end
% cumCounts = cumsum(counts, 1);
% 
% fig13 = figure("Position", [200 100 1200 750]);
% ax13 = polaraxes(fig13);
% hold on
% hBars = gobjects(length(uniqueFlags), 1);
% for j = length(uniqueFlags):-1:1
%     hBars(j) = polarhistogram(ax13, 'BinEdges', binEdges, 'BinCounts', cumCounts(j,:), 'FaceColor', colorMap(j,:), 'FaceAlpha', 1, 'EdgeColor', 'k');
% end
% % annotation('arrow', [0.225 0.175], [0.8 0.8], 'Color', 'y', 'LineWidth', 2.5)
% ax13.FontSize = 12;
% ax13.RGrid = 'off';
% ax13.RTickLabel = {};
% ax13.ThetaTick = [0 90 180 270];
% ax13.ThetaTickLabel = {'x', 'y', '', ''};
% axis([0 360 0 90000])
% r_limits = ax13.RLim;
% r_min = r_limits(1);
% r_offset = 1.2 * (r_limits(2) - r_min);
% quadrants = {
%     'I',   pi/4,   r_min + r_offset;  % Top-Right
%     'II',  3*pi/4, r_min + r_offset;  % Top-Left
%     'III', 5*pi/4, r_min + r_offset;  % Bottom-Left
%     'IV',  7*pi/4, r_min + r_offset   % Bottom-Right
%     };
% faintColor = [0.4, 0.4, 0.4];
% for i = 1:size(quadrants, 1)
%     text(quadrants{i,2}, quadrants{i,3}, quadrants{i,1}, ...
%         'Color', faintColor, ...
%         'FontSize', 20, ...
%         'FontWeight', 'bold', ...
%         'HorizontalAlignment', 'center', ...
%         'VerticalAlignment', 'middle', ...
%         'Parent', ax13);
% end
% colormap(colorMap(1:6,:))
% cb13 = colorbar;
% clim([-0.5 5.5])
% cb13.Ticks = 0:5;
% cb13.TickLabels = [string(0:4), "5+"];
% ylabel(cb13, "Periapses", 'Interpreter', 'latex', 'FontSize', 16, 'Rotation', 0, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
% cb13.Label.Position = cb13.Label.Position+[-1.8 3.1 0];
% % title("$B_{1}$-Cent. Sun-$B_{1}$ Rot.: JC = "+JC, 'Interpreter', 'latex', 'FontSize', 20)
% set(gca, 'Color', 'w');
% view(2)
% hold off
% ax13.SortMethod = 'childorder';
% % exportgraphics(fig13, 'EscapeBCR4BP_13.png', 'BackgroundColor', 'w')