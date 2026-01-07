%% Initializtion 
% V'에 대해서 1차로 가정하고, 1차항의 최적 계수를 먼저 찾은 다음 나머지를 다항식으로 피팅
% 근데 V'의 1차항 계수를 최적화하는게 제대로 작동하는지를 모르겠어서, 상수항도 넣어야 하는지 확인 필요
% 그리고 다항식으로 V에 대한 함수가 엄청 잘 뽑아지지 않음


clc;
% clear all;
close all;
%%
tic;

scaling_factor = 1/800*2*pi*4.62*4.62/4; % stroke to mm^3

figure;
subplot(1, 3, 1); plot(V); grid on;
subplot(1, 3, 2); plot(Vdot); grid on;
subplot(1, 3, 3); plot(P); grid on;

figure;
plot(V, P); grid on;

%% Another multivariate + more terms

a1 = V;
a2 = Vdot;
b = P;

N = 3;
M = 2;
A = a1.^(0:N);
B = a2.^(0:M);


fileID = fopen("data_summary.txt", "a");
            warning('off', 'all');

best_norm = inf;
cnt = 1;
for i = 3:N
    for j=2:M           
        clearvars X
        X = [];
        names = [];
        for k=0:i
            for l=0:j
                if ~(k == 0 && l == 0)
                    X = [X, A(:, k+1).*B(:, l+1)];
                end
            end
        end
        model = fitlm(X, b);
        if model.MSE < best_norm
            clearvars X_opt
            X_opt = X;
            clearvars model_opt
            model_opt = model;
            best_norm = model.MSE;
            fprintf("UPDATE!! V^%d and dV/dt^%d, norm: %f\n", i, j, model_opt.Rsquared.Ordinary);
        end
        % fprintf("(%d, %d)\n", i, j);
        [RMSE, R2_adj, AICc, BIC] = fitting_evaluation_noprint(b, predict(model, X), nnz(table2array(model_opt.Coefficients(:, 1))));
        SUMMARY(cnt, 1) = i;
        SUMMARY(cnt, 2) = j;
        SUMMARY(cnt, 3) = RMSE;
        cnt = cnt + 1;
    end
end
toc

figure;
% subplot(2, 2, 1);
hold on; grid on;
plot(a1, b, '*', 'Color', 'b', 'MarkerSize', 3);
plot(a1, predict(model_opt, X_opt), 'O', 'Color', 'r', 'MarkerSize', 3);
% subplot(2, 2, 3);
figure;
hold on; grid on;
plot(b, '*', 'Color', 'b', 'MarkerSize', 3);
plot(predict(model_opt, X_opt), 'O', 'Color', 'r', 'MarkerSize', 3);
figure;
hold on; grid on;
plot(b-predict(model_opt, X_opt), '*', 'Color', 'k', 'MarkerSize', 3);

coeff = table2array(model_opt.Coefficients);
coeff(:, 2:4) = [];
k_inf = [];
c_inf = [];
k_def = [];
c_def = [];

stiff = @(c, v, dv) (c(4) + c(5)*dv + c(6)*dv*dv) + (c(7)*2*v + c(8)*2*v*dv + c(9)*2*v*dv*dv) + (c(10)*3*v*v + c(11)*3*v*v*dv + c(12)*3*v*v*dv*dv);
damp  = @(c, v, dv) (c(2) + c(3)*2*dv) + (c(5)*v + c(6)*2*v*dv) + (c(8)*v*v + c(9)*2*v*v*dv) + (c(11)*v*v*v + c(12)*2*v*v*v*dv);
for i=1:length(V)
    if V(i) > 300
        if Vdot(i) > 0
            k_inf = [k_inf, stiff(coeff, V(i), Vdot(i))];
            c_inf = [c_inf, damp(coeff, V(i), Vdot(i))];
        elseif Vdot(i) < 0
            k_def = [k_def, stiff(coeff, V(i), Vdot(i))];
            c_def = [c_def, damp(coeff, V(i), Vdot(i))];
        end
    end
end

figure;
subplot(1, 2, 1);
hold on; grid on;
for i=1:length(V)
    plot(V(i), stiff(coeff, V(i), Vdot(i)), '.');
end
subplot(1, 2, 2);
hold on; grid on;
for i=1:length(V)
    plot(Vdot(i), damp(coeff, V(i), Vdot(i)), '.');
end


figure;
subplot(2, 2, 1); plot(k_inf); title('k inf');
subplot(2, 2, 2); plot(c_inf); title('c inf');
subplot(2, 2, 3); plot(k_def); title('k def');
subplot(2, 2, 4); plot(c_def); title('c def');

summ = [mean(k_inf), std(k_inf);
    mean(c_inf), std(c_inf);
    mean(k_def), std(k_def);
    mean(c_def), std(c_def);
    mean([k_inf, k_def]), std([k_inf, k_def]);
    mean([c_inf, c_def]), std([c_inf, c_def])];