%% MPC - COM ANTIUNWINDING- Usando YALMIP  - Heterogeneo
% Comparacao com o artigo Kohler2024 - Controle centralizado
% Nao eh uma reproducao dos resultador de Kohler2024, a metodologia do artigo 
% foi aplicada para o nosso sistema
% Apesar do metodo de Kohler ter sido usado pra controle istribuido, aqui
% ele foi adaptado pro caso centralizado
% Autor: Aline Isabel
% Data: 01/12/2026
clc;clear;
% close all;
%--------------------------------------------------------------------
% Load parametros
Parametros_yalmip
options2 = odeset('Reltol',1e-6,'AbsTol',1e-6); %ode45

tic
Time =  tic;

kend = 100;
custo = zeros(1,kend);

% Estados iniciais - Int Duplo - ocorre unw
x{1}(:,1) = [pi/3;10]; x{2}(:,1) = [pi/10;0]; x{3}(:,1) = [pi/3;-5];

% Step 1 - Inicializacao

controller = mpc_controller(A,B,C,N,Q,R,P,bo,Oq,Sf,nx,np,ny,Su,bu,Tx,Tu,nt,Ni,na); % Cria o problema

%Loop
for k = 1:kend
    

        input = [];
    for i = 1:na
        input = [input ;x{i}(:,k)];
    end
    

    [sol, diagnostics, ~, ~, controller] = controller(input);
    % 
    % x_sol{i} = sol{1};
    % u_sol{i} = sol{2};
    % xbar_sol{i}(:,k) = sol{3};
    % ybar_sol{i}(:,k) = sol{4};
    % nu_sol{i}(:,k) = sol{5};
    % ubar_sol{i}(:,k) = sol{6};
    % 
    % u_opt{i}(:,k) = u_sol{i}(:,1);
        for i = 1 : na
        x_sol{i} = sol{i};
        u_sol{i} = sol{na+i};
        xbar_sol{i}(:,k) = sol{2*na+i};
        ybar_sol{i}(:,k) = sol{3*na+i};
        ubar_sol{i}(:,k) = sol{4*na+i};

    end
            nu_sol(:,k) = sol{5*na+1};
    % Opt
    for i = 1:na
        u_opt{i}(:,k) = u_sol{i}(1);
    end
    
    % % teste custo
    % for i = 1:na
    %     for m = 1: N
    % custo(k) = custo(k) + (x_sol{i}(:,m)-xbar_opt{i})'*Q{i}*(x_sol{i}(:,m)-xbar_opt{i});
    % custo(k) = custo(k) + (u_sol{i}(:,m)-ubar_opt{i})'*R{i}*(u_sol{i}(:,m)-ubar_opt{i});
    % % Vj = 
    %     end
    % custo(k) = custo(k) + (x_sol{i}(:,N+1)-xbar_opt{i})'*Q{i}*(x_sol{i}(:,N+1)-xbar_opt{i});
    % for j = 1: size(Ni{i},1)
    % custo(k) = custo(k) + ((ybar_opt{i})-(ybar_opt{(Ni{i}(j))})+2*pi*nu_opt{i}(j))'*(ybar_opt{i}-(ybar_opt{(Ni{i}(j))})+2*pi*nu_opt{i}(j));
    % % custo(k) = custo(k)+ epsilon*nu(j)'*nu(j);
% end
    
% Aplicar controle step 2
    % Simulacao e evolucao dos estados
    for i = 1:na
    x{i}(:,k+1) = A{i}*x{i}(:,k)+B{i}*u_opt{i}(:,k);
    end

end

% tempo
toc
Tempo_total = toc(Time)
t = 0.1*[0:kend];


%% Plots
figure (102)
hold on
grid on; xlim([0 t(end)])
for i = 1:na
plot(t(1:end-1),u_opt{i},'r','LineStyle',':','LineWidth',2); hold on;
end
hold on; box on;  legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('u')


for i = 1:na
figure (i)
hold on
grid on; xlim([0 t(end)])
plot(t,x{i}(1,:),'r','LineStyle',':','Color',[0.85,0.33,0.10],'LineWidth',2); hold on;
plot(t,x{i}(2,:),'r','LineStyle',':','Color',[0.00,0.45,0.74],'LineWidth',2)
hold on;
stairs(t(1:end-1),xbar_sol{i}(1,:),'--k','linewidth',1)
hold on; box on;
xlabel('Tempo [s]')
ylabel(sprintf('Agente %d', i))
legend('$x_1$','$x_2$','$\bar{x}_i$', 'Interpreter', 'latex', 'FontSize', 14,'Location','northoutside','Orientation','horizontal')
end

figure (100)
hold on
grid on; xlim([0 t(end)])
for i = 1:na
plot(t,x{i}(1,:),'r','LineStyle',':','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_sol{i}(1,:),'--k','linewidth',1)
end
hold on; box on; legend('Ag1', 'xbar1_Ag1', 'Ag2','xbar1_Ag2','Ag3','xbar1_Ag3');
xlabel('Tempo [s]'); ylabel('x1')

figure (101)
hold on
grid on; xlim([0 t(end)])
for i =1:na
plot(t,x{i}(2,:),'r','LineStyle',':','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_sol{i}(2,:),'--k','linewidth',1)
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('x2')


e12 = abs(exp(1j*x{1}(1,:))-exp(1j*x{2}(1,:))); e13 = abs(exp(1j*x{1}(1,:))-exp(1j*x{3}(1,:))); e23 = abs(exp(1j*x{2}(1,:))-exp(1j*x{3}(1,:)));

figure (13)
subplot(3,1,1)
hold on
grid on; xlim([0 t(end)])
plot(t,e12,'--b','LineWidth',1.5); hold on;
hold on;  box on;
 ylabel('e_{12}')

subplot(3,1,2)
hold on
grid on; xlim([0 t(end)])
plot(t,e13,'--b','LineWidth',1.5); hold on;
hold on;  box on;
 ylabel('e_{13}')

subplot(3,1,3)
hold on
grid on; xlim([0 t(end)])
plot(t,e23,'--b','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('e_{23}')
% 

e = zeros(1,size(x{1},2));  

for i = 1:na-1
    for j = i+1:na
        e = e + sum(abs(exp(1j*x{i}(1,:))-exp(1j*x{j}(1,:))),1)+ sum(abs(exp(1j*x{i}(2,:))-exp(1j*x{j}(2,:))),1);
    end
end


figure (130)
hold on
grid on; xlim([0 t(end)])
plot(t,e,'--b','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('Soma dos erros de estado')


for i =1:na
    figure (i+200)
    hold on
grid on; 
plot(t(:,1:end-1),nu_sol(i,:),'r','LineStyle',':','LineWidth',1.5); hold on;
xlabel('Tempo [s]'); ylabel(sprintf('nu_{opt} - Comunicacao %d', i))
hold on; box on; 
ylim([-2 2])
end



figure (151)
hold on
grid on; 
for i =1:na
plot(t(:,1:end-1),ybar_sol{i}(1,:),'r','LineStyle',':','LineWidth',1.5); hold on;
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('ybar_{opt}')
