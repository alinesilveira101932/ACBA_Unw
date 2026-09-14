function controller = mpc_controller(A,B,C,N,Q,R,P,bo,Oq,Sf,nx,nu,ny,Su,bu,Tx,Tu,nt,Ay,by,Ni,na,i)

yalmip('clear');

IndiceAgente = i;

x0 = sdpvar(nx,1);

for j = 1:na
  ysol{j} = sdpvar(ny,1);
end

% Parametrizado em termos de q para igualdade de equilibrio no conjunto
% terminal

% Variaveis
  U = sdpvar(nu,N);
  X = sdpvar(nx,N+1);
  qbar = sdpvar(nt,1);
  xbar = Tx*qbar;
  ubar = Tu*qbar;
  ybar = sdpvar(ny,1);
 
% Equilibrios
bf = bo - Oq*qbar;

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
    constraints = [constraints, Ay*ybar <= by];

% Acoplamento de saida
    constraints = [constraints, [(A-eye(nx)) B; C zeros(ny,nu)]*[xbar;ubar] == [zeros(nx,1); ybar]];
      % constraints = [constraints, [xbar;ubar] == inv([(A-eye(nx)) B; C zeros(ny,nu)])*[zeros(nx,1); ybar]];

% Grafo com anti-unwinding
    for j = 1: size(Ni,1)
        % e = abs(YBAR-rsol{(Ni(j))});
        % ei = rem(e, 2*pi);
        % objective = objective + ei'*ei;
        objective = objective + ((ybar)-(ysol{(Ni(j))}))'*((ybar)-(ysol{(Ni(j))}));
        % objective = objective + ((ybar+2*pi*v)-(ysol{(Ni(j))}+2*pi*v{(Ni(j))}))'*((ybar+2*pi*v)-(ysol{(Ni(j))}+2*pi*v{(Ni(j))}));
    end

 
% Solucionar
ops = sdpsettings('verbose',0,'solver','gurobi','usex0',1);
outputs = [{X} {U} {xbar} {ybar}];
controller = optimizer(constraints,objective,ops,[{x0} ,ysol],outputs);

end