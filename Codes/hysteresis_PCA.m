clc;
clear all;
close all;

%% import data (stroke vs. pressure)
trial = 10;
temp1 = dir(append("set", num2str(trial), "_*"));
temp2 = dir(append(temp1(1).name, "\", "COM3*.txt"));
fileID2 = fopen(append(temp1(1).name, "\", temp2(1).name), "r"); append(temp1(1).name, "\", temp2(1).name)

% hr min sec flag pressure stroke cycle
data = fscanf(fileID2, "%d:%d:%d:%d -> F: %d P: %f, %f, %f d: %d, %d, %d cycle: %d\n", [12, Inf])';

[N, ~] = size(data);
t2 = 60*60*data(:, 1) + 60*data(:, 2) + data(:, 3) + 0.001*data(:, 4);
flag = data(:, 5);
p = data(:, 6:8);
s = data(:, 9:11);
cycle = data(:, 12);
clearvars data

%% general plot
figure;
subplot(1, 2, 1);
hold on;
plot(t2-t2(1), p(:, 1));
plot(t2-t2(1), p(:, 2));
plot(t2-t2(1), p(:, 3));
hold off;

subplot(1, 2, 2);
hold on;
plot(s(:, 1));
% plot(t2-t2(1), s(:, 2));
% plot(t2-t2(1), s(:, 3));
hold off;

%% stroke vs. pressure
figure;
hold on;
grid on;
plot(s(:, 1), p(:, 1));
plot(s(:, 2), p(:, 2));
plot(s(:, 3), p(:, 3));
title('Stroke vs. Pressure');
hold off;

%% Data treatment
n_inf = [0, 0, 0];
n_def = [0, 0, 0];
st = [0, 0, 0];
ed = [0, 0, 0];
sdot = zeros(N, 3);
% bias_a = 40;
% bias_b = 60;
bias_a = 8;
bias_b = 6;
for i=3:N    
    for j=1:3
        if(s(i, j) > s(i-1, j) && s(i-1, j) > s(i-2, j))
           if st(j) == 0
               st(j) = i;
           end
           ed(j) = i;               
        else
            if (st(j) ~= 0 && st(j) < ed(j))
                b = polyfit(t2(st(j):ed(j)), s(st(j):ed(j), j), 1);
                sdot(st(j):ed(j), j) = b(1);
                for k=(st(j)+bias_a):(ed(j)-bias_b)
                    n_inf(j) = n_inf(j) + 1;
                    inf_idx(n_inf(j), j) = k;
                end
            end
            st(j) = 0;
        end
    end
end
st = [0, 0, 0];
ed = [0, 0, 0];
for i=3:N    
    for j=1:3
        if(s(i, j) < s(i-1, j) && s(i-1, j) < s(i-2, j))
           if st(j) == 0
               st(j) = i;
           end
           ed(j) = i;
        else
            if (st(j) ~= 0 && st(j) < ed(j))
                b = polyfit(t2(st(j):ed(j)), s(st(j):ed(j), j), 1);
                sdot(st(j):ed(j), j) = b(1);
                for k=(st(j)+bias_a):(ed(j)-bias_b)
                    n_def(j) = n_def(j) + 1;
                    def_idx(n_def(j), j) = k;
                end
            end
            st(j) = 0;
        end
    end
end
% figure;
% hold on;
% plot(t2, s(:, 1));
% plot(t2, sdot(:, 1));
% hold off;

inf_1 = s(inf_idx(1:n_inf(1), 1), 1);
inf_2 = sdot(inf_idx(1:n_inf(1), 1), 1);
inf_3 = p(inf_idx(1:n_inf(1), 1), 1);
def_1 = s(def_idx(1:n_def(1), 1), 1);
def_2 = sdot(def_idx(1:n_def(1), 1), 1);
def_3 = p(def_idx(1:n_def(1), 1), 1);
inf_acc = [inf_1, inf_2, inf_3];
def_acc = [def_1, def_2, def_3];

% set 1 -> 18.712, -12.195
% set 2 -> 15.477, -12.2
% set 3 -> 11.587, -9.45
% set 4 -> 8.006, -6.133
% set 5 -> 4.857, -2.719

trial = 16;
save(sprintf("data\\acc_%d.mat", trial), "inf_acc");
save(sprintf("data2\\acc_%d.mat", trial), "def_acc");


%% fitting
X1 = [];
for i=1:5
    x = load(sprintf("data\\acc_%d.mat", i));
    X1 = [X1; x.inf_acc];
    clearvars x
end
%num_datasets = length(X1);
[coeff1,score1,latent1,tsquared1,explained1,mu1] = pca((X1 - mean(X1)) ./ std(X1));

X2 = [];
for i=1:5
    x = load(sprintf("data2\\acc_%d.mat", i));
    X2 = [X2; x.def_acc];
    clearvars x
end
%num_datasets = length(X2);
[coeff2,score2,latent2,tsquared2,explained2,mu2] = pca((X2 - mean(X2)) ./ std(X2));

%%
X = [X1; X2];
[coeff3,score3,latent3,tsquared3,explained3,mu3] = pca((X - mean(X)) ./ std(X));
% [coeff3,score3,latent3,tsquared3,explained3,mu3] = pca(X);
% 
% figure;
% scatter(score3(:,1), score3(:,2));  % First two principal components
% xlabel('PC1');
% ylabel('PC2');
% title('PCA Score Plot');
% 
% figure;
% bar(explained3);
% xlabel('Principal Components');
% ylabel('Variance Explained (%)');
% title('Explained Variance of Each Principal Component');
% 
% figure;
% scatter3(score3(:,1), score3(:,2), score3(:,3));
% xlabel('PC1');
% ylabel('PC2');
% zlabel('PC3');
% title('3D PCA Score Plot');
% 
% figure;
% scatter(score3(:,1), X(:, 3), 'b.');
% xlabel('PC1 Scores');
% ylabel('Pressure');
% title('PC1 Scores vs. Pressure');
% 
% figure;
% scatter3(score3(:,1), score3(:,2), X(:, 3), 'r.');
% xlabel('PC1');
% ylabel('PC2');
% zlabel('Pressure');
% title('3D Scatter Plot of PC1, PC2 vs. Pressure');

% Assuming pressure and volume are column vectors
r_pv = corrcoef(X(:, 3), X(:, 1));  % Returns correlation matrix
disp(['Correlation between Pressure and Volume: ', num2str(r_pv(1,2))]);
r_pr = corrcoef(X(:, 3), X(:, 2));  % Returns correlation matrix
disp(['Correlation between Pressure and Rate: ', num2str(r_pr(1,2))]);
