%% Initializtion 
% 팽창과 수축 모두 V에 대한 n차, V'에 대한 m차 다항함수로 피팅하는 코드


clc;
clear all;
close all;

P_inf = [];
V_inf = [];
Vdot_inf = [];
scaling_factor = 1/800*2*pi*4.62*4.62/4; % stroke to mm^3
for i=1:5
    x = load(sprintf("data\\acc_%d.mat", i));
    % x.inf_acc(:, 1) = (x.inf_acc(:, 1) - min(x.inf_acc(:, 1))) * scaling_factor;
    % x.inf_acc(:, 1:2) = x.inf_acc(:, 1:2) * scaling_factor;
    V_inf = [V_inf; x.inf_acc(:, 1)];
    Vdot_inf = [Vdot_inf; x.inf_acc(:, 2)];
    P_inf = [P_inf; x.inf_acc(:, 3)];
    clearvars x
end

P_def = [];
V_def = [];
Vdot_def = [];
for i=1:5
    x = load(sprintf("data2\\acc_%d.mat", i));
    % x.def_acc(:, 1) = (x.def_acc(:, 1) - max(x.def_acc(:, 1))) * scaling_factor;
    % x.def_acc(:, 1:2) = x.def_acc(:, 1:2) * scaling_factor;
    V_def = [V_def; x.def_acc(:, 1)];
    Vdot_def = [Vdot_def; x.def_acc(:, 2)];
    P_def = [P_def; x.def_acc(:, 3)];
    clearvars x
end

for i=length(P_def):(-1):1
    if P_def(i) < -12.15
        P_def(i) = [];
        V_def(i) = [];
        Vdot_def(i) = [];
    end
end

figure;
subplot(2, 3, 1);
plot(V_inf); grid on;
subplot(2, 3, 2);
plot(Vdot_inf); grid on;
subplot(2, 3, 3);
plot(P_inf); grid on;

subplot(2, 3, 4);
plot(V_def); grid on;
subplot(2, 3, 5);
plot(Vdot_def); grid on;
subplot(2, 3, 6);
plot(P_def); grid on;

ANS = findBestPolyVDotModel(V_inf, Vdot_inf, P_inf, V_def, Vdot_def, P_def, ...
    7, 1);

prm = ANS.params;
n1 = ANS.degrees.degV_infl + 1;
n2 = ANS.degrees.degVdot_infl + 1;
n3 = ANS.degrees.degV_defl + 1;
n4 = ANS.degrees.degVdot_defl + 1;
p1 = flip(prm(1:n1));
prm(1:n1) = [];
p2 = flip(prm(1:n2));
prm(1:n2) = [];
p3 = flip(prm(1:n3));
prm(1:n3) = [];
p4 = flip(prm);

figure;
subplot(1, 2, 1);
hold on; grid on;
plot(V_inf, P_inf, '*', 'Color', 'b', 'MarkerSize', 3);
plot(V_inf, polyval(p1, V_inf)+polyval(p2, Vdot_inf), 'O', 'Color', 'r', 'MarkerSize', 3);
subplot(1, 2, 2);
hold on; grid on;
plot(V_def, P_def, '*', 'Color', 'b', 'MarkerSize', 3);
plot(V_def, polyval(p3, V_def)+polyval(p4, Vdot_def), 'O', 'Color', 'r', 'MarkerSize', 3);

function bestPolynomials = findBestPolyVDotModel( ...
    V_infl, Vdot_infl, P_infl, ...
    V_defl, Vdot_defl, P_defl, ...
    maxDegV, maxDegVdot)

    %----------------------------------------------------------------------
    % 1) Define the search space for polynomial degrees
    %    We'll search all combos where degV_infl <= maxDegV, degVdot_infl <= maxDegVdot,
    %    and similarly for deflation. This can become large quickly, so adjust if needed.
    %----------------------------------------------------------------------
    degRangeV    = 1:maxDegV;
    degRangeVdot = 0:maxDegVdot;  % allow 0 if you want no velocity term possible

    %----------------------------------------------------------------------
    % 2) Initialize tracking variables for the best result
    %----------------------------------------------------------------------
    bestResnorm   = Inf;
    bestParams    = [];
    bestDegrees   = struct('degV_infl',[],'degVdot_infl',[], ...
                           'degV_defl',[],'degVdot_defl',[]);

    % Optimization options
    options = optimoptions('lsqnonlin','Display','none','MaxIter',1000);

    %----------------------------------------------------------------------
    % 3) Nested loops over all degree combos for inflation and deflation
    %----------------------------------------------------------------------
    cnt = 1;
    for degV_infl  = degRangeV
        for degVdot_infl = degRangeVdot
            for degV_defl  = degRangeV
                for degVdot_defl = degRangeVdot

                    % Build an initial parameter guess (all zeros) for the expansions:
                    %   - #polyInInfl = degV_infl+1 + degVdot_infl+1
                    %   - #polyInDefl = degV_defl+1 + degVdot_defl+1
                    % => total param count = (#polyInInfl) + (#polyInDefl)
                    numParamInfl = (degV_infl+1) + (degVdot_infl+1);
                    numParamDefl = (degV_defl+1) + (degVdot_defl+1);
                    params0 = zeros(numParamInfl + numParamDefl,1);

                    % Residual function handle
                    residualFun = @(prms) residualExp( ...
                        prms, ...
                        V_infl, Vdot_infl, P_infl, degV_infl, degVdot_infl, ...
                        V_defl, Vdot_defl, P_defl, degV_defl, degVdot_defl);

                    % Solve using lsqnonlin
                    [params_opt, resnorm] = lsqnonlin(residualFun, params0, [], [], options);

                    % Check if best so far
                    if resnorm < bestResnorm
                        bestResnorm = resnorm;
                        bestParams  = params_opt;
                        bestDegrees.degV_infl     = degV_infl;
                        bestDegrees.degVdot_infl  = degVdot_infl;
                        bestDegrees.degV_defl     = degV_defl;
                        bestDegrees.degVdot_defl  = degVdot_defl;
                    end
                    disp(cnt/maxDegV/maxDegV/(maxDegVdot+1)/(maxDegVdot+1));
                    cnt = cnt + 1;
                end
            end
        end
    end

    %----------------------------------------------------------------------
    % 4) Display/Store the best result
    %----------------------------------------------------------------------
    fprintf('Best combination:\n');
    disp(bestDegrees);
    fprintf('resnorm = %.6f\n',bestResnorm);

    % Recompute final predictions for plotting, etc.
    bestPolynomials = struct();
    bestPolynomials.degrees = bestDegrees;
    bestPolynomials.params  = bestParams;
    bestPolynomials.resnorm = bestResnorm;

    % Optional: generate final predictions to visualize
    % [ ~, PpredInfl, PpredDefl ] = residualExp( ...
    %    bestParams, V_infl, Vdot_infl, P_infl, bestDegrees.degV_infl, bestDegrees.degVdot_infl, ...
    %    V_defl, Vdot_defl, P_defl, bestDegrees.degV_defl, bestDegrees.degVdot_defl);

    % figure; etc... plot to see final fits
end

%%---------------------------------------------------------------------
%% Build a polynomial expansion for a vector X up to degree deg:
function M = buildPoly(X, deg)
    % M will have columns: [ X^0, X^1, ..., X^deg ]
    M = ones(length(X), deg+1);
    for d = 1:deg
        M(:,d+1) = X.^d;
    end
end

%%---------------------------------------------------------------------
%% Residual function: 
%%   prms is the entire parameter vector for both inflation and deflation.
%%   We build expansions for V_infl, Vdot_infl, and multiply by the params to get P_pred_infl.
%%   Similarly for deflation. Then combine residuals.
function [res, Ppred_infl, Ppred_defl] = residualExp( ...
    prms, ...
    V_infl, Vdot_infl, P_infl, degV_infl, degVdot_infl, ...
    V_defl, Vdot_defl, P_defl, degV_defl, degVdot_defl)

    % 1) Build expansions for inflation
    MV_infl   = buildPoly(V_infl, degV_infl);      % [ #samples_infl x (degV_infl+1) ]
    MVdot_infl= buildPoly(Vdot_infl, degVdot_infl);% [ #samples_infl x (degVdot_infl+1) ]
    nParamInfl= (degV_infl+1) + (degVdot_infl+1);

    % 2) Extract inflation parameters
    beta_infl = prms(1 : (degV_infl+1));  % for volume polynomial
    idx2      = (degV_infl+1) + (degVdot_infl+1);
    gamma_infl= prms(degV_infl+2 : nParamInfl);   % for velocity polynomial

    % 3) Build expansions for deflation
    MV_defl   = buildPoly(V_defl, degV_defl);
    MVdot_defl= buildPoly(Vdot_defl, degVdot_defl);
    nParamDefl= (degV_defl+1) + (degVdot_defl+1);

    % 4) Extract deflation parameters
    beta_defl = prms(nParamInfl+1 : nParamInfl+(degV_defl+1));
    gamma_defl= prms(nParamInfl+(degV_defl+1)+1 : nParamInfl+nParamDefl);

    % 5) Compute predictions
    Ppred_infl = MV_infl * beta_infl + MVdot_infl * gamma_infl;   % [ #samples_infl x 1 ]
    Ppred_defl = MV_defl * beta_defl + MVdot_defl * gamma_defl;   % [ #samples_defl x 1 ]

    % 6) Residuals
    resInfl = Ppred_infl - P_infl;
    resDefl = Ppred_defl - P_defl;
    res = [resInfl; resDefl];
end
