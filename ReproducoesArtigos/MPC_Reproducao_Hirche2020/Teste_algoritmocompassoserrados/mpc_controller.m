function controller = mpc_controller(A,B,C,N,Q,R,P,bo,Oq,Sf,na,nx,nu,ny,Su,bu,Tx,Tu,nt,Ay,by,Ni)

yalmip('clear');

for i = 1:na
x0{i} = sdpvar(nx{i},1);
end

% Parametrizado em termos de q para igualdade de equilibrio no conjunto
% terminal

% Variaveis
for i = 1: na
  U{i} = sdpvar(nu{i},N);
  X{i} = sdpvar(nx{i},N+1);
  qbar{i} = sdpvar(nt{i},1);
  xbar{i} = Tx{i}*qbar{i};
  ubar{i} = Tu{i}*qbar{i};
  ybar{i} = sdpvar(ny{i},1);
  ysol{i} = sdpvar(ny{i},1);
end

% Equilibrios
for i =1:na
bf{i} = bo{i} - Oq{i}*qbar{i};
end

constraints = [];
objective = 0;

% Inicial
for i = 1:na
constraints = [constraints, X{i}(:,1) == x0{i}];
end

% Ao longo do horizonte
for i = 1:N
    for j = 1:na
        objective = objective + (X{j}(:,i)-xbar{j})'*Q{j}*(X{j}(:,i)-xbar{j}) + (U{j}(:,i)-ubar{j})'*R{j}*(U{j}(:,i)-ubar{j});
        constraints = [constraints, Su{j}*U{j}(:,i) <= bu{j}];        
        constraints = [constraints, X{j}(:,i+1) == A{j}*X{j}(:,i)+B{j}*U{j}(:,i)];
    end
end

% Final
for j = 1:na
    objective = objective + (X{j}(:,N+1)-xbar{j})'*P{j}*(X{j}(:,N+1)-xbar{j});
    constraints = [constraints, Sf{j}*X{j}(:,N+1) <= bf{j}];
    constraints = [constraints, (Sf{j}*Tx{j} + Oq{j})*qbar{j} <= bo{j}];
    constraints = [constraints, Ay*ybar{j} <= by];
end

% Acoplamento de saida
for i = 1:na
     constraints = [constraints, [(A{i}-eye(nx{i})) B{i}; C{i} zeros(ny{i},nu{i})]*[xbar{i};ubar{i}] == [zeros(nx{i},1); ybar{i}]];
     % constraints = [constraints, [xbar{i};ubar{i}] == inv([(A{i}-eye(nx{i})) B{i}; C{i} zeros(ny{i},nu{i})])*[zeros(nx{i},1); ybar{i}]];
end

% Grafo
for i = 1:na
    for j = 1: size(Ni{i},1)
       objective = objective + (ybar{i}-ysol{(Ni{i}(j))})'*(ybar{i}-ysol{(Ni{i}(j))});
    end
end

% Solucionar
ops = sdpsettings('verbose',0,'solver','gurobi');
outputs = [X U xbar ybar];
controller = optimizer(constraints,objective,ops,[x0 ,ysol],outputs);

end