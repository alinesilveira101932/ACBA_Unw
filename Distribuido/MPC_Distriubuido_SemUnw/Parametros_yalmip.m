%% Parametros
% Auxiliar
% Autor: Aline Isabel
% Data: 09/11/2026
%--------------------------------------------------------------------

% Geral
na = 3; % numero de agentes
N = 40; % Horizonte de predicao
Tc = 0.1; % Periodo de amostragem



% Planta - cada agente heterogeneo
% A{1} = [1 0; 1 1]; B{1} = [1;0]; C{1} = [1 0;0 1];
% A{2} = [1 0 1 0;0 1 0 1; 0 0 1 0; 0.2 0 0 -0.1]; B{2} = [0;0;1;0]; C{2} = [1 0 0 0;0 1 0 0];
% A{3} = [0.9 0 1 0;0 1.1 0 1; 0 0 1 0;0 0 0 1]; B{3} = [0 0;0 0; 1 0; 0 1;]; C{3} = [1 0 0 0;0 1 0 0];
for i = 1:na
Ac{i} = [0 1; 0 0];
Bc{i} = [0;1];
C{i} = [1 0];

% b = 2;
% Ac{i} = [0 1; 0 -b];
% Bc{i} = [0;1];
% C{i} = [1 0];
end
% Grafo
Ni{1} = 2; Ni{2} = [1;3]; Ni{3} = 2;

% Matrizes de Peso - cada agente heterogeneo
for i=1:na
Q{i} = 0.05*0.4*[20 0; 0 1];
R{i} = 0.05*0.8;
end
for i = 1:na
% Discretizacao - cada agente heterogeneo
[A{i},B{i}] = c2dm(Ac{i},Bc{i},[],[],Tc, 'zoh');

% LQR
[K{i},P{i}] = dlqr(A{i},B{i},Q{i},R{i});
Af{i} = A{i}-B{i}*K{i};
end

% Dimencoes da planta - cada agente heterogeneo
for i = 1:na
nx{i} = length(A{i});
nu{i} = size(B{i},2);
ny{i} = size(C{i},1);
end

%% Restricoes 
% Su *u <= bu
% umax{1} = 5;  umin{1}  = -5; % Ag1
% umax{2} = 5;  umin{2}  = -5; % Ag2
% u1max{3} = 5;  u1min{3}  = -5;  % Ag3
% 
% % Sx*x <= bx
% 
% x1max{1} = 200; x1min{1} = -100; x2max{1} = 500; x2min{1} = -100; % Ag1
% x1max{2} = 400; x1min{2} = -200; x2max{2} = 400; x2min{2} = -100; % Ag2
% x1max{3} = 2000; x1min{3} = -2000; x2max{3} = 2000; x2min{3} = -2000; % Ag3
% 
% % Matrizes
% Su{1} = [1; -1]; bu{1} = [umax{1}; -umin{1}]; % Ag1
% Su{2} = [1; -1]; bu{2} = [umax{2}; -umin{2}]; % Ag2
% Su{3} = [1 0; -1 0; 0 1; 0 -1]; bu{3} = [u1max{3}; -u1min{3};u2max{3}; -u2min{3}]; % Ag3
% 
% Sx{1} = [1 0; -1 0;0 1;0 -1]; bx{1} = [x1max{1} ; -x1min{1}; x2max{1}; -x2min{1}]; % Ag2
% Sx{2} = [1 0 0 0; -1 0 0 0; 0 1 0 0; 0 -1 0 0; 0 0 1 0; 0 0  -1 0; 0 0 0 1; 0 0 0 -1]; 
% bx{2} = [x1max{2} ; -x1min{2}; x2max{2} ; -x2min{2};x3max{2} ; -x3min{2}; x4max{2}; -x4min{2}]; % Ag2
% Sx{3} = [1 0 0 0; -1 0 0 0; 0 1 0 0; 0 -1 0 0; 0 0 1 0; 0 0  -1 0; 0 0 0 1; 0 0 0 -1]; 
% bx{3} = [x1max{3} ; -x1min{3}; x2max{3} ; -x2min{3} ;x3max{3} ; -x3min{3}; x4max{3}; -x4min{3}]; % Ag3

% Su *u <= bu
for i = 1 :na
umax = 5;  umin = -5;

% Sx*x <= bx
x1max = 1000; x1min = -1000;
x2max = 1000; x2min = -1000;

Su{i} = [1; -1];
Sx{i} = [1 0; -1 0; 0 1; 0 -1]; 

bx{i} = [x1max ; -x1min; x2max; -x2min];
bu{i} = [umax; -umin];
end

omega = 0.99;
for i = 1:na
ex{i} = (1-omega)*bx{i};
eu{i} = (1-omega)*bu{i}; 
end


%% Determinar O_psi_inf - com respeito a q -> xbar e ubar
for i = 1:na
H{i} = [A{i}-eye(nx{i}) B{i}]; T{i} = null(H{i});
Tx{i} = T{i}(1:nx{i},:); Tu{i} = T{i}(nx{i}+1:end,:);
nt{i} = size(T{i},2);

Gamma{i} = [eye(nx{i}) zeros(nx{i},nt{i}); -K{i} K{i}*Tx{i}+Tu{i}; zeros(nx{i},nx{i}) Tx{i}; zeros(nu{i},nx{i}) Tu{i}];
Apsi_f{i} = [Af{i} B{i}*K{i}*Tx{i}+B{i}*Tu{i}; zeros(nt{i},nx{i}) eye(nt{i})];

Spsi{i} = blkdiag(Sx{i},Su{i},Sx{i},Su{i});
bpsi{i} = [bx{i}; bu{i}; bx{i}-ex{i}; bu{i}-eu{i}];

max_iter = 180;
tol = 1e-3;

[So{i},bo{i},Si{i},bi{i}] = Oinf_MAS(Apsi_f{i},Gamma{i},Spsi{i},bpsi{i},max_iter,tol);

O_psi_inf{i} = Polyhedron('H',[So{i} bo{i}]); % Declaração de Oinf como objeto do MPT Toolbox

% Determinar Oinf a partir de O_psi_inf
Ox{i} = So{i}(:,1:nx{i});
Oq{i} = So{i}(:,nx{i}+1:end);
Sf{i} = Ox{i};

end

%% Conjunto Y
% for i = 1:na
% % Projecao de Oinf em q_i:
% S_q{i} = O_psi_inf{i}.projection(nx{i}+1 : nx{i}+nt{i});
% S_q{i}.minHRep();
% 
% % Mapeia para o espaço de saida: ybar = C*xs = C*Tx*q
% M{i} = C{i}*Tx{i};
% Omega_i_s{i} = S_q{i}.affineMap(M{i});   
% end
% 
% % Intersecção global
% Yglobal = Omega_i_s{1};
% for i = 2:na
%     Yglobal = Yglobal & Omega_i_s{i};
% end
% Yglobal.minHRep();
% Vy = Yglobal.V;
% Ay = [Yglobal.A;  Yglobal.Ae; -Yglobal.Ae];
% by = [Yglobal.b;  Yglobal.be; -Yglobal.be];


%% Parametros auxiliares
% for i = 1:na
%     Tau{i} = [A{i}-eye(nx{i}), B{i};
%                C{i},            zeros(ny{i}, nu{i})];
%     lbar{i} = norm(pinv(Tau{i}), 2)^2; 
% end
% 
% for i = 1:na
%     beta{i} = max(eig(P{i})) / min(eig(Q{i}));
% end
% 
% Le = zeros(na);
% for i = 1:na
%     Le(i,i) = numel(Ni{i});
%     for jj = 1:numel(Ni{i})
%         Le(i,Ni{i}(jj)) = -1;
%     end
% end
% eigL = sort(eig(Le));
% lambda2_L   = eigL(2);
% lambdamax_L = eigL(end);
% Delta       = max(cellfun(@numel, Ni));
% 
% for i = 1:na
%     Pinv = inv(P{i});
%     Aj = Ox{i};                          
%     Cj = Ox{i}*Tx{i} + Oq{i};      
%     Vtheta = S_q{i}.V; 
% 
%     cand = [];
%     for r = 1:size(Aj,1)
%         a_r = Aj(r,:);
%         c_r = Cj(r,:);
%         denom = a_r*Pinv*a_r';
%         if denom > 1e-9
%             worst_theta = max(Vtheta*c_r');
%             margem = bo{i}(r) - worst_theta;
%             cand(end+1) = max(margem,0)^2/denom; 
%         end
%     end
%     alpha{i} = min(cand);
%     eta{i}   = sqrt(alpha{i}/beta{i});
% end
% 
% if size(Vy,1) > 1
%     D = pdist(Vy);          
%     diamY = max(D);
% else
%     diamY = 0;
% end
% y_max = (Delta*diamY)^2;
% 
% for i = 1:na
%     k_i = lambdamax_L + 2*beta{i}*max(eig(Q{i}))*lbar{i};
% 
%     eps_max_i = min(1/Delta, (eta{i}/2)/sqrt(max(eig(Q{i}))*y_max*lbar{i}));
% 
%     epsilon{i} = min(1/k_i, eps_max_i);
% 
%     c_eps_i = epsilon{i}*(2 - epsilon{i}*k_i);
%     gamma{i} = min([ c_eps_i/(4*beta{i}^2),eta{i}^2/(4*beta{i}*y_max), eta{i}^2/y_max ]);
% end

% epsilon{1} = 0.1; epsilon{2} = 0.1; epsilon{3} = 0.1; 
% gamma{1} = 0.1; gamma{2} = 0.1; gamma{3} = 0.1; 