% Teste Oinf
clc;clear;close all;
A = [0.8,0.1,0.1,0,0;
    0,0.9,0,0.1,0;
    0.1,0.1,0.6,0.1,0.1;
    0,0.1,0.1,0.8,0;
    0.1,0.1,0,0,0.8];

B = [-0.1,0.1;
    0.1,-0.2;
    0,-0.3;
    0.08,0.1;
    0.2,0.08];

% Dimencoes da planta
nx = length(A);
nu = size(B,2);
 % A = 0.98*A;

% Matrizes de Peso
Q = [1 0 0 0 0; 0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1];
W = 0.01;
R = [2.5*12.5144    5.8500
    5.8500   17.6198];

% LQR
[K,P] = dlqr(A,B,Q,R);
Af = A-B*K;

%% Restricoes 
umax = 0.30;  umin = -0.30;
Su = [1 0; -1 0;0 1;0 -1];
bu = [umax; -umin;umax;-umin];
eu = 1e-3*ones(1*size(bu,1),1);
%%
% Spsi = blkdiag(Su,Su);
% bpsi = [bu;bu-eu];
% Spsi = [Spsi zeros(2*nu*nu,nx)];
% 
% Apsi_f = [Af B*K B;zeros(nx,nx) eye(nx) zeros(nx,nu);zeros(nu,nx) zeros(nu,nx) eye(nu)];
% Gamma = [-K K eye(nu); zeros(nu,nx) zeros(nu,nx) eye(nu);zeros(nx,nx) eye(nx) zeros(nx,nu)];
%%
% H = [A-eye(nx) B]; T = null(H);
% Tx = T(1:nx,:); Tu = T(nx+1:end,:);
% nt = size(T,2);
% 
% Gamma = [-K K*Tx+Tu; zeros(nu,nx) Tu];
% 
% Spsi = blkdiag(Su,Su);
% bpsi = [bu; bu-eu];
% 
% Apsi_f = [Af B*K*Tx+B*Tu; zeros(nu,nx) eye(nu)];
%%
Sxbar = [A-eye(nx);-A+eye(nx)];
bxubar = [zeros(nx,1)+1e-3*ones(nx,1); zeros(nx,1)];
Subar = [B;-B];

Gamma = [-K K eye(nu); zeros(nu,nx) zeros(nu,nx) eye(nu);zeros(nx,nx) eye(nx) zeros(nx,nu)];
Spsi_1 = blkdiag(Su,Su);
bpsi_1 = [bu;bu-eu];
Spsi = [Spsi_1 zeros(2*nu*nu,nx); [zeros(2*nx,nu) Subar Sxbar]];
bpsi = [bu;bu-eu;bxubar];
Apsi_f = [Af B*K B;zeros(nx,nx) eye(nx) zeros(nx,nu);zeros(nu,nx) zeros(nu,nx) eye(nu)];

%%
S = Spsi*Gamma;
b = bpsi;

Ae = [zeros(nx,nx) (A-eye(nx)) B];

be = zeros(nx,1);

%% =============================================================

O = Polyhedron('A',S,'b',b);

% Sistema autonomo em lambda
sys = LTISystem('A', Apsi_f);

Oinf = sys.invariantSet('X', O,'maxIterations',80)

% %%
% q = 0.25*[1;1];
% So = Oinf.A;
% bo = Oinf.b;
% Ox = So(:,1:nx);
% Oq = So(:,nx+1:end);
% 
% %%
% Sf1 = Ox;
% bf1 = bo-Oq*q;
% Sf_x1 = Sf1(:,3:4);
% O_x_1 = Polyhedron('H',[Sf_x1 bf1]);
% % Ox1 = projection(O_x_1,1:2);
% figure (89) ; plot(O_x_1,'Color','g')
% % Oinf_Psi = Gamma*So;