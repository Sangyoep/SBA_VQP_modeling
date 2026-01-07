%% Initializtion 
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


%% Shared V_dot coefficient

function residuals = residuals_function(params, V_infl, dVdt_infl, P_infl, V_defl, dVdt_defl, P_defl, deg_infl, deg_defl)
    % Extract parameters
    num_beta_infl = deg_infl + 1;
    num_beta_defl = deg_defl + 1;
    beta_infl = params(1:num_beta_infl);
    beta_defl = params(num_beta_infl+1:num_beta_infl+num_beta_defl);
    c = params(end);
    
    % Compute polynomial values
    P_pred_infl = polyval(beta_infl, V_infl) + c * dVdt_infl;
    P_pred_defl = polyval(beta_defl, V_defl) + c * dVdt_defl;
    
    % Compute residuals
    residuals_infl = P_pred_infl - P_infl;
    residuals_defl = P_pred_defl - P_defl;
    
    % Combine residuals
    residuals = [residuals_infl; residuals_defl];
end

% Degrees of polynomials
deg_infl = 3; % Adjust as needed
deg_defl = 3; % Adjust as needed

% Initial guesses
beta_infl0 = zeros(deg_infl + 1, 1);
beta_defl0 = zeros(deg_defl + 1, 1);
c0 = 0; % For shared c

% Combine initial parameters
% For shared c
params0 = [beta_infl0; beta_defl0; c0];

% Optimization options
options = optimoptions('lsqnonlin', 'Display', 'iter');

[params_opt, resnorm] = lsqnonlin(@(params) residuals_function(params, V_inf, Vdot_inf, P_inf, V_def, Vdot_def, P_def, deg_infl, deg_defl), params0, [], [], options);

% For shared c
num_beta_infl = deg_infl + 1;
num_beta_defl = deg_defl + 1;
beta_infl_opt = params_opt(1:num_beta_infl);
beta_defl_opt = params_opt(num_beta_infl+1:num_beta_infl+num_beta_defl);
c_opt = params_opt(end);

figure;
subplot(1, 2, 1);
hold on; grid on;
plot(V_inf, P_inf, '*', 'Color', 'b', 'MarkerSize', 3);
plot(V_inf, polyval(beta_infl_opt, V_inf) + c_opt * Vdot_inf, 'O', 'Color', 'r', 'MarkerSize', 3);
subplot(1, 2, 2);
hold on; grid on;
plot(V_def, P_def, '*', 'Color', 'b', 'MarkerSize', 3);
plot(V_def, polyval(beta_defl_opt, V_def) + c_opt * Vdot_def, 'O', 'Color', 'r', 'MarkerSize', 3);



%% Different V_dot coefficients

function residuals = residuals_function_penalty(params, V_infl, dVdt_infl, P_infl, V_defl, dVdt_defl, P_defl, deg_infl, deg_defl, lambda)
    % Extract parameters
    num_beta_infl = deg_infl + 1;
    num_beta_defl = deg_defl + 1;
    beta_infl = params(1:num_beta_infl);
    beta_defl = params(num_beta_infl+1:num_beta_infl+num_beta_defl);
    c_infl = params(end-1);
    c_defl = params(end);
    
    % Compute polynomial values
    P_pred_infl = polyval(beta_infl, V_infl) + c_infl * dVdt_infl;
    P_pred_defl = polyval(beta_defl, V_defl) + c_defl * dVdt_defl;
    
    % Compute residuals
    residuals_infl = P_pred_infl - P_infl;
    residuals_defl = P_pred_defl - P_defl;
    
    % Penalty term
    penalty = sqrt(lambda) * abs(c_infl - c_defl);
    
    % Combine residuals
    residuals = [residuals_infl; residuals_defl; penalty];
end

% Degrees of polynomials
deg_infl = 5; % Adjust as needed
deg_defl = 3; % Adjust as needed

% Initial guesses
beta_infl0 = zeros(deg_infl + 1, 1);
beta_defl0 = zeros(deg_defl + 1, 1);

% For different c coefficients
c_infl0 = 3.5181/500;
c_defl0 = 3.176/500;

% Combine initial parameters
% For different c
params0 = [beta_infl0; beta_defl0; c_infl0; c_defl0];

% Optimization options
% options = optimoptions('lsqnonlin', 'Display', 'iter');
options = optimoptions('lsqnonlin', 'Display', 'iter', 'MaxIter', 1000, 'MaxFunEvals', 2000, 'Algorithm', 'levenberg-marquardt');

lambda = 0.1; % Adjust the penalty weighting factor as needed
[params_opt, resnorm] = lsqnonlin(@(params) residuals_function_penalty(params, V_inf, Vdot_inf, P_inf, V_def, Vdot_def, P_def, deg_infl, deg_defl, lambda), params0, [], [], options);


%{
problem = createOptimProblem('lsqnonlin', 'x0', params0, 'objective', @(params) residuals_function_penalty(params, V_infl_norm, dVdt_infl_norm, P_infl_norm, V_defl_norm, dVdt_defl_norm, P_defl_norm, deg_infl, deg_defl, lambda), params0, [], [], options);
ms = MultiStart('Display', 'iter');
[params_opt, resnorm] = run(ms, problem, 10); % 10 starting points
%}

% For different c
num_beta_infl = deg_infl + 1;
num_beta_defl = deg_defl + 1;
beta_infl_opt = params_opt(1:num_beta_infl);
beta_defl_opt = params_opt(num_beta_infl+1:num_beta_infl+num_beta_defl);
c_infl_opt = params_opt(end-1);
c_defl_opt = params_opt(end);

figure;
subplot(1, 2, 1);
hold on; grid on;
plot(V_inf, P_inf, '*', 'Color', 'b', 'MarkerSize', 3);
plot(V_inf, polyval(beta_infl_opt, V_inf) + c_infl_opt * Vdot_inf, 'O', 'Color', 'r', 'MarkerSize', 3);
subplot(1, 2, 2);
hold on; grid on;
plot(V_def, P_def, '*', 'Color', 'b', 'MarkerSize', 3);
plot(V_def, polyval(beta_defl_opt, V_def) + c_defl_opt * Vdot_def, 'O', 'Color', 'r', 'MarkerSize', 3);

%% independent fitting

function residuals = residuals_function_single(params, V, dVdt, P, deg)
    % Extract parameters
    num_beta = deg + 1;
    beta = params(1:num_beta);
    c = params(end);
    
    % Compute polynomial values
    P_pred = polyval(beta, V) + c * dVdt;
    
    % Compute residuals
    residuals = P_pred - P;        
end

% Degrees of polynomials
deg_infl = 4; % Adjust as needed
deg_defl = 3; % Adjust as needed

% Initial guesses
beta_infl0 = zeros(deg_infl + 1, 1);
beta_defl0 = zeros(deg_defl + 1, 1);
% beta_infl0 = [-0.2152; 0.5166; 6.2009; 12.483; 7.7491+1.1735-3.5181];
% beta_defl0 = [0.8836; 5.3137; 10.953; 7.7209+0.3145-3.176];

% For different c coefficients
c_infl0 = -3.5181/500;
c_defl0 = -3.176/500;


% Combine initial parameters
% For different c
params0_infl = [beta_infl0; c_infl0;];
params0_defl = [beta_defl0; c_defl0;];

% Optimization options
% options = optimoptions('lsqnonlin', 'Display', 'iter');
options = optimoptions('lsqnonlin', 'Display', 'iter', 'MaxIter', 1000, 'MaxFunEvals', 2000, 'Algorithm', 'levenberg-marquardt');

% For different c
[params_opt_infl, resnorm_infl] = lsqnonlin(@(params) residuals_function_single(params, V_inf, Vdot_inf, P_inf, deg_infl), params0_infl, [], [], options);
num_beta_infl = deg_infl + 1;
beta_infl_opt = params_opt_infl(1:num_beta_infl);
c_infl_opt = params_opt_infl(end);

[params_opt_defl, resnorm_defl] = lsqnonlin(@(params) residuals_function_single(params, V_def, Vdot_def, P_def, deg_defl), params0_defl, [], [], options);
num_beta_defl = deg_defl + 1;
beta_defl_opt = params_opt_defl(1:num_beta_defl);
c_defl_opt = params_opt_defl(end);

figure;
subplot(1, 2, 1);
hold on; grid on;
plot(V_inf, P_inf, '*', 'Color', 'b', 'MarkerSize', 3);
% plot(V_inf, polyval(beta_infl_opt, V_inf) + c_infl_opt * Vdot_inf, 'O', 'Color', 'r', 'MarkerSize', 3);
plot(V_inf, P_inf + c_infl0 * Vdot_inf, 'O', 'Color', 'r', 'MarkerSize', 3);
subplot(1, 2, 2);
hold on; grid on;
plot(V_def, P_def, '*', 'Color', 'b', 'MarkerSize', 3);
% plot(V_def, polyval(beta_defl_opt, V_def) + c_defl_opt * Vdot_def, 'O', 'Color', 'r', 'MarkerSize', 3);
plot(V_def, P_def + c_defl0 * Vdot_def, 'O', 'Color', 'r', 'MarkerSize', 3);