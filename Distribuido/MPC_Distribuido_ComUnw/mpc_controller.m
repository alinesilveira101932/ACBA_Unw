function controller = mpc_controller(A,B,C,N,Q,R,P,bo,Oq,Sf,nx,np,ny,Su,bu,Tx,Tu,nt,Ni,na,i)

% yalmip('clear');

IndiceAgente = i;

x0 = sdpvar(nx,1);

for j = 1:na
  ysol{j} = sdpvar(ny,1);
end

% Parametrizado em termos de q para igualdade de equilibrio no conjunto
% terminal

% Variaveis
  U = sdpvar(np,N);
  X = sdpvar(nx,N+1);
  qbar = sdpvar(nt,1);
  xbar = Tx*qbar;
  ubar = Tu*qbar;
  ybar = sdpvar(ny,1);
  
  % e = sdpvar(ny, size(Ni, 1));
    epsilon = 1e-3;

% Equilibrios
bf = bo - Oq*qbar;

% anti-unwinding
nu = intvar(size(Ni,1),1);

constraints = [];
objective = 0;

% Inicial
constraints = [constraints, X(:,1) == x0];

% Ao longo do horizonte
for j = 1:N
        objective = objective + (X(:,j)-xbar)'*Q*(X(:,j)-xbar) + (U(:,j)-ubar)'*R*(U(:,j)-ubar);
        constraints = [constraints, Su*U(:,j) <= bu];        
        constraints = [constraints, X(:,j+1) == A*X(:,j)+B*U(:,j)];
end

% Final
    objective = objective + (X(:,N+1)-xbar)'*P*(X(:,N+1)-xbar);
    constraints = [constraints, Sf*X(:,N+1) <= bf];
    constraints = [constraints, (Sf*Tx + Oq)*qbar <= bo];

% Equilibiro
    constraints = [constraints, [(A-eye(nx)) B; C zeros(ny,np)]*[xbar;ubar] == [zeros(nx,1); ybar]];

% Consenso
    for j = 1: size(Ni,1)
    objective = objective + ((ybar)-(ysol{(Ni(j))})+2*pi*nu(j))'*((ybar)-(ysol{(Ni(j))})+2*pi*nu(j));
    objective = objective+ epsilon*nu(j)'*nu(j);
    % constraints = [constraints, e(:,j) == ybar - ysol{Ni(j)} + 2*pi*nu(j)];
    % objective = objective + e(:,j)' * e(:,j);
    disp(is(nu(j), 'integer'));
    end

% Solucionar
ops = sdpsettings('verbose',1,'solver','gurobi', 'gurobi.IntegralityFocus', 1,'gurobi.OutputFlag', 1,'gurobi.IntFeasTol',1e-6);
outputs = [{X} {U} {xbar} {ybar} {nu} {ubar}];
controller = optimizer(constraints,objective,ops,[{x0} ,ysol],outputs);

end