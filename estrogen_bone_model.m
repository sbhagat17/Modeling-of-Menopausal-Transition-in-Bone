% estrogen_bone_sweep.m
% 
% companion to estrogen_bone_model.m
%
% problem with the single-run model: I picked Kd and tau myself, so of
% course it showed an effect. this file doesn't pick them. it runs the
% same model over the whole plausible range of both and asks one thing:
%
% on day 7, how many fold apart are the fast and slow arms?
%
% fold change because that is what qPCR actually gives you (delta-delta-Ct
% is a fold change). with n = 4 we could probably call 1.5-fold real.
% anything under that is not worth sampling for.
%
% short version of the answer: tau controls everything, Kd does almost
% nothing, and the current design never clears 1.5-fold for any value of
% either one.


%% assumptions
%
% all ten assumptions from estrogen_bone_model.m still hold. two more
% here:
%
% -> tauR and tauG are set equal. if the pilot says RANKL and OPG
%      respond on clearly different timescales this needs redoing.
%
% -> the ranges below are my judgement of plausible, not measured
%      bounds. Kd 2 to 500 pg/mL goes from well below our low dose to
%      well above our high dose. tau 0.1 to 20 days goes from faster
%      than one medium change to longer than the whole culture. if the
%      truth is outside these, this plot says nothing about it.

clear; clc; close all;


%% fixed settings

dt    = 0.02;                      % days. coarser than the main model
                                   % because this runs ~1000 times.
                                   % checked against 0.005, same to 2 dp.
T     = 21;
t     = 0 : dt : T;
knots = [0 2 4 6 8 10 12 14 21];
day7  = round(7/dt) + 1;


%% the three arms we are comparing

slow     = [64.5 60.0 56.1 50.3 42.6 35.5 29.7 21.0 21.0];
fast_now = [64.5 64.5 64.5 64.5 60.0 50.3 35.5 21.0 21.0];   % starts d8, current plan
fast_new = [64.5 60.0 35.5 21.0 21.0 21.0 21.0 21.0 21.0];   % starts d2, proposed

% build the staircases once, they don't depend on Kd or tau
E_slow     = stepProfile(t, knots, slow);
E_fast_now = stepProfile(t, knots, fast_now);
E_fast_new = stepProfile(t, knots, fast_new);


%% sweep 1 - vary tau, hold Kd at a few values

tau_list = logspace(log10(0.1), log10(20), 40);
Kd_fixed = [5 20 80 320];

fold_now_tau = zeros(4, 40);
fold_new_tau = zeros(4, 40);

for k = 1:4
    for i = 1:40
        Kd  = Kd_fixed(k);
        tau = tau_list(i);

        rg_slow = runArm(E_slow,     Kd, tau, dt);
        rg_now  = runArm(E_fast_now, Kd, tau, dt);
        rg_new  = runArm(E_fast_new, Kd, tau, dt);

        fold_now_tau(k,i) = rg_now(day7) / rg_slow(day7);
        fold_new_tau(k,i) = rg_new(day7) / rg_slow(day7);
    end
end


%% sweep 2 - vary Kd, hold tau at a few values

Kd_list   = logspace(log10(2), log10(500), 40);
tau_fixed = [0.3 1 3 10];

fold_now_Kd = zeros(4, 40);
fold_new_Kd = zeros(4, 40);

for k = 1:4
    for i = 1:40
        Kd  = Kd_list(i);
        tau = tau_fixed(k);

        rg_slow = runArm(E_slow,     Kd, tau, dt);
        rg_now  = runArm(E_fast_now, Kd, tau, dt);
        rg_new  = runArm(E_fast_new, Kd, tau, dt);

        fold_now_Kd(k,i) = rg_now(day7) / rg_slow(day7);
        fold_new_Kd(k,i) = rg_new(day7) / rg_slow(day7);
    end
end


%% print what came out

fprintf('\nday-7 fast/slow fold difference\n\n');

fprintf('effect of tau (at Kd = 20):\n');
fprintf('%8s %10s %10s\n','tau','current','proposed');
for i = 1:6:40
    fprintf('%8.2f %10.2f %10.2f\n', tau_list(i), fold_now_tau(2,i), fold_new_tau(2,i));
end

fprintf('\neffect of Kd (at tau = 1):\n');
fprintf('%8s %10s %10s\n','Kd','current','proposed');
for i = 1:6:40
    fprintf('%8.0f %10.2f %10.2f\n', Kd_list(i), fold_now_Kd(2,i), fold_new_Kd(2,i));
end

fprintf('\nrange over everything tested:\n');
fprintf('  current   %.2f to %.2f fold\n', ...
        min([fold_now_tau(:); fold_now_Kd(:)]), max([fold_now_tau(:); fold_now_Kd(:)]));
fprintf('  proposed  %.2f to %.2f fold\n\n', ...
        min([fold_new_tau(:); fold_new_Kd(:)]), max([fold_new_tau(:); fold_new_Kd(:)]));


%% figure

grey = [0.55 0.55 0.55];
blue = [0.15 0.39 0.92];
shades_now = [0.75 0.75 0.75; 0.60 0.60 0.60; 0.45 0.45 0.45; 0.30 0.30 0.30];
shades_new = [0.65 0.78 1.00; 0.40 0.60 0.98; 0.15 0.39 0.92; 0.05 0.22 0.60];

figure('Color','w','Position',[80 120 1100 460]);

% ---- left: how the answer depends on tau
subplot(1,2,1); hold on;
for k = 1:4
    semilogx(tau_list, fold_now_tau(k,:), '-', 'Color', shades_now(k,:), 'LineWidth', 1.6);
    semilogx(tau_list, fold_new_tau(k,:), '-', 'Color', shades_new(k,:), 'LineWidth', 1.6);
end
set(gca,'XScale','log');
plot([0.1 20], [1.5 1.5],     ':', 'Color', 'r', 'LineWidth', 1.3);
plot([0.1 20], [1/1.5 1/1.5], ':', 'Color', 'r', 'LineWidth', 1.3);
plot([0.1 20], [1 1],         '-', 'Color', grey, 'LineWidth', 0.8);
xlabel('\tau   response time constant (days)');
ylabel('day-7 fold difference, fast / slow');
title({'A   \tau is what matters', ...
       'each design drawn at Kd = 5, 20, 80, 320'});
ylim([0.5 2.7]); xlim([0.1 20]); box on;
text(0.13, 2.45, 'proposed (both start d2)', 'Color', blue, 'FontSize', 9);
text(0.13, 0.62, 'current (fast starts d8)', 'Color', [0.3 0.3 0.3], 'FontSize', 9);
text(6, 1.56, 'detectable', 'Color', 'r', 'FontSize', 8);

% ---- right: how little the answer depends on Kd
subplot(1,2,2); hold on;
for k = 1:4
    semilogx(Kd_list, fold_now_Kd(k,:), '-', 'Color', shades_now(k,:), 'LineWidth', 1.6);
    semilogx(Kd_list, fold_new_Kd(k,:), '-', 'Color', shades_new(k,:), 'LineWidth', 1.6);
end
set(gca,'XScale','log');
plot([2 500], [1.5 1.5],     ':', 'Color', 'r', 'LineWidth', 1.3);
plot([2 500], [1/1.5 1/1.5], ':', 'Color', 'r', 'LineWidth', 1.3);
plot([2 500], [1 1],         '-', 'Color', grey, 'LineWidth', 0.8);
xlabel('K_d   (pg/mL)');
title({'B   K_d barely matters - lines are nearly flat', ...
       'each design drawn at \tau = 0.3, 1, 3, 10 days'});
ylim([0.5 2.7]); xlim([2 500]); box on;


%% the model - same equations as estrogen_bone_model.m
% copied in rather than kept in a separate file, so this script runs on
% its own without anyone having to fix their MATLAB path

function RG = runArm(E, Kd, tau, dt)
    occ = E ./ (E + Kd);          % ERa occupancy, Hill n = 1

    n = length(E);
    R = zeros(1,n);
    G = zeros(1,n);
    R(1) = 1 - occ(1);            % start at steady state for the first E2
    G(1) = occ(1);

    for i = 2:n
        R(i) = R(i-1) + dt * ( (1 - occ(i-1)) - R(i-1) ) / tau;
        G(i) = G(i-1) + dt * (      occ(i-1)  - G(i-1) ) / tau;
    end

    RG = R ./ G;
    % mineral is skipped here. the sweep is about day-7 signalling, and
    % mineral at day 7 is nowhere near detectable anyway.
end


function E = stepProfile(t, knots, vals)
% estradiol staircase, not interpolation - the medium gets swapped and then sits
    E = zeros(size(t));
    for i = 1:length(knots)-1
        inside = t >= knots(i) & t < knots(i+1);
        E(inside) = vals(i);
    end
    E(t >= knots(end)) = vals(end);
end