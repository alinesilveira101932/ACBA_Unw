function controller = mpc_controller(A,B,C,N,Q,R,P,bo,Oq,Sf,nx,np,ny,Su,bu,Tx,Tu,nt,Ni,na,i)

% yalmip('clear');

x0 = sdpvar(nx{1}+nx{2}+nx{3},1);

% for j = 1:na
%   ysol{j} = sdpvar(ny,1);
% end

% Parametrizado em termos de q para igualdade de equilibrio no conjunto
% terminal

% Variaveis
for i = 1: na
  U{i} = sdpvar(np{i},N);
  X{i} = sdpvar(nx{i},N+1);
  qbar{i} = sdpvar(nt{i},1);
  xbar{i} = Tx{i}*qbar{i};
  ubar{i} = Tu{i}*qbar{i};
  ybar{i} = sdpvar(ny{i},1);
end 
  
% e = sdpvar(ny, size(Ni, 1));
    epsilon = 1e-3;

% Equilibrios
for i = 1:na
bf{i} = bo{i} - Oq{i}*qbar{i};
end 

% anti-unwinding

nu = intvar(na*(na-1)/2,1);


constraints = [];
objective = 0;

% Inicial
for i = 1:na
constraints = [constraints, X{i}(:,1) == x0(nx{i}*i-1:nx{i}*i)];
end

% Ao longo do horizonte
for i = 1:N
        % objective = objective + (X(:,j)-xbar)'*Q*(X(:,j)-xbar) + (U(:,j)-ubar)'*R*(U(:,j)-ubar);
        % constraints = [constraints, Su*U(:,j) <= bu];        
        % constraints = [constraints, X(:,j+1) == A*X(:,j)+B*U(:,j)];

            for j = 1:na
        objective = objective + (X{j}(:,i)-xbar{j})'*Q{j}*(X{j}(:,i)-xbar{j}) + (U{j}(:,i)-ubar{j})'*R{j}*(U{j}(:,i)-ubar{j});
        constraints = [constraints, Su{j}*U{j}(:,i) <=bu{j}];
        constraints = [constraints, X{j}(:,i+1) == A{j}*X{j}(:,i)+B{j}*U{j}(:,i)];
        constraints = [constraints, (A{j}-eye(nx{j}))*xbar{j} + B{j}*ubar{j} == 0];
            end
end

% Final
for i = 1:na
    objective = objective + (X{i}(:,N+1)-xbar{i})'*P{i}*(X{i}(:,N+1)-xbar{i});
    constraints = [constraints, Sf{i}*X{i}(:,N+1) <= bf{i}];
    constraints = [constraints, (Sf{i}*Tx{i} + Oq{i})*qbar{i} <= bo{i}];
end

% Equilibiro
for i = 1:na
    constraints = [constraints, [(A{i}-eye(nx{i})) B{i}; C{i} zeros(ny{i},np{i})]*[xbar{i};ubar{i}] == [zeros(nx{i},1); ybar{i}]];
end

% % Consenso
% for i = 1:na
%     for j = 1: na
%         if j ~= i
%     objective = objective + ((ybar{i})-(ybar{j})+2*pi*nu{1}(i,j))'*((ybar{i})-(ybar{j})+2*pi*nu{1}(i,j));
%         end
%     end
% end

% Consenso
idx = 1;
for i = 1:(na - 1)
    for j = (i + 1):na
        % idx = 1 -> (1,2) | idx = 2 -> (1,3) | idx = 3 -> (2,3)
    objective = objective + ((ybar{i})-(ybar{j})+2*pi*nu(idx))'*((ybar{i})-(ybar{j})+2*pi*nu(idx));
        idx = idx + 1;
    end
end

% Solucionar
ops = sdpsettings('verbose',1,'solver','gurobi', 'gurobi.IntegralityFocus', 1,'gurobi.OutputFlag', 1,'gurobi.IntFeasTol',1e-6);
outputs = [X(:)', U(:)', xbar(:)', ybar(:)', ubar(:)', {nu}];
controller = optimizer(constraints,objective,ops,[{x0}],outputs);

end