%%% rotEMToRotSB1
%%% Jonathan LeFevre Richmond
%%% C: 5 November 2026

function [rotSB1Times, rotSB1States] = rotEMToRotSB1(muSB1, m4, a4, tstarEM, tstarSB1, times, states)

thetaSdot = sqrt((m4+1)/(a4^3))-1;
rotSB1States = zeros(length(times), 7);
for j = 1:length(times)
    thetaS = states(j,7);
    C = [-cos(thetaS), -sin(thetaS), 0; sin(thetaS), -cos(thetaS), 0; 0, 0, 1];
    Cdot = thetaSdot.*[sin(thetaS), -cos(thetaS), 0; cos(thetaS), sin(thetaS), 0; 0, 0, 0];
    N = [(1/a4).*C, zeros(3, 4); sqrt(a4/(m4+1)).*Cdot, sqrt(a4/(m4+1)).*C, zeros(3,1); zeros(1,6), -1];
    rotSB1States(j,:) = (N*states(j,:)'+[1-muSB1; zeros(5,1); pi])';
end
rotSB1Times = (tstarEM/tstarSB1).*times;