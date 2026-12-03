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
np{i} = size(B{i},2);
ny{i} = size(C{i},1);
end

%% Restricoes 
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

Gamma{i} = [eye(nx{i}) zeros(nx{i},nt{i}); -K{i} K{i}*Tx{i}+Tu{i}; zeros(nx{i},nx{i}) Tx{i}; zeros(np{i},nx{i}) Tu{i}];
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
