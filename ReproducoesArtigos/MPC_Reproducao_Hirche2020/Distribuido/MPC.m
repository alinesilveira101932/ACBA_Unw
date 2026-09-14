%% MPC - Usando YALMIP - sem anti Unwinding - Heterogeneo
% Reproducao artigo Hirche2020 - Controle distribuido
% Autor: Aline Isabel
% Data: 09/09/2026
clc;clear;
close all;
%--------------------------------------------------------------------
% Load parametros
Parametros_yalmip
options2 = odeset('Reltol',1e-6,'AbsTol',1e-6); %ode45

tic
Time =  tic;

kend = 100;
sumSaidas = 0;

% Estados iniciais
x{1}(:,1) = [0;4.2]; x{2}(:,1) = [3;1;0;0]; x{3}(:,1) = [-1;-2;0;0];

% Step 1 - Inicializacao
for i = 1:na
    ysol{i}(:,1) = zeros(ny{i},1);
    controller{i} = mpc_controller(A{i},B{i},C{i},N,Q{i},R{i},P{i},bo{i},Oq{i},Sf{i},nx{i},nu{i},ny{i},Su{i},bu{i},Tx{i},Tu{i},nt{i},Ay,by,Ni{i},na); % Cria o problema
end

%Loop
for k = 1:kend

    % Check Step 2
    if k~=1
    
        for i = 1:na
            sumSaidas = 0;
            for j = 1: size(Ni{i},1)
                sumSaidas = sumSaidas + (ybar_opt{i}(:,k-1)-ybar_opt{(Ni{i}(j))}(:,k-1))'*(ybar_opt{i}(:,k-1)-ybar_opt{(Ni{i}(j))}(:,k-1));
            end
        check1 = (x{i}(:,k-1)-xbar_opt{i}(:,k-1))'*Q{i}*(x{i}(:,k-1)-xbar_opt{i}(:,k-1));
        check2 = gamma{i}*sumSaidas;
       
            if check1 < check2                
                dif = 0;
                    for j = 1:size(Ni{i},1)
                    dif = dif + (ybar_opt{Ni{i}(j)}(:,k-1) - ybar_opt{i}(:,k-1));
                    end
                ysol{i}(:,k) = ybar_opt{i}(:,k-1) + epsilon{i}*dif;                
            else
                ysol{i}(:,k) = ybar_opt{i}(:,k-1);
            end
        end
    end

    % Solucao step 3
    % Inicial - primeira informacao disponivel
    % ycomm = ysol;

    for i = 1:na
        % % Grafo
        % for j = 1: size(Ni{i},1)
        %     ysol_vizinhos{j} =  ycomm{(Ni(j))};
        % end
        IndiceAgentes = i;
    
    input = {x{i}(:,k), ysol{1}(:,k), ysol{2}(:,k), ysol{3}(:,k)};
    
    % Solucao
    [sol, diagnostics] = controller{i}{input};

    x_sol{i} = sol{1};
    u_sol{i} = sol{2};
    xbar_opt{i}(:,k) = sol{3};
    ybar_opt{i}(:,k) = sol{4};

    u_opt{i}(:,k) = u_sol{i}(:,1);

    % Comunicacao entre agentes - atualizacao de solucao
    ysol{i}(:,k) = ybar_opt{i}(:,k);
    end

    % Aplicar controle step 4
    % Simulacao e evolucao dos estados
    for i = 1:na
    x{i}(:,k+1) = A{i}*x{i}(:,k)+B{i}*u_opt{i}(:,k);
    end

    %----------------------------------------------------------------------------------------------
    % % inicial
    % input = {x{1}(:,k), x{2}(:,k), x{3}(:,k), ysol{1}(:,k), ysol{2}(:,k), ysol{3}(:,k)};
    % 
    % % Primeira Solucao
    % [sol, diagnostics] = controller{input};
    % 
    % for i = 1 : na
    %     ybar_sol{i}(:,k) = sol{3*na+i};
    %     ysol{i}(:,k) = ybar_sol{i}(:,k);
    % end
    % 
    % % Segunda Solucao
    % % inicial
    % 
    % input = {x{1}(:,k), x{2}(:,k), x{3}(:,k), ysol{1}(:,k),ysol{2}(:,k),ysol{3}(:,k)};
    % 
    % [sol, diagnostics] = controller{input};
    % 
    % for i = 1 : na
    %     x_sol{i} = sol{i};
    %     u_sol{i} = sol{na+i};
    %     xbar_opt{i}(:,k) = sol{2*na+i};
    %     % ubar_opt{i}(:,k) = sol{3*na+i};
    %     ybar_opt{i}(:,k) = sol{3*na+i};
    % end
    % 
    % % Opt
    % for i = 1:na
    %     u_opt{i}(:,k) = u_sol{i}(:,1);
    % end
    % 
    % % Simulacao e evolucao dos estados
    % for i = 1:na
    % x{i}(:,k+1) = A{i}*x{i}(:,k)+B{i}*u_opt{i}(:,k);
    % end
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
plot(t(1:end-1),u_opt{i},'LineStyle','-','LineWidth',2); hold on;
end
hold on; box on;
xlabel('Tempo [s]'); ylabel('u')


for i = 1:na
figure (i)
hold on
grid on; xlim([0 t(end)])
plot(t,x{i}(1,:),'LineStyle','-','Color',[0.85,0.33,0.10],'LineWidth',2); hold on;
plot(t,x{i}(2,:),'LineStyle','-','Color',[0.00,0.45,0.74],'LineWidth',2)
hold on;
stairs(t(1:end-1),xbar_opt{i}(1,:),'--k','linewidth',1)
hold on; box on;
xlabel('Tempo [s]')
ylabel(sprintf('Agente %d', i))
legend('$x_1$','$x_2$','$\bar{x}_i$', 'Interpreter', 'latex', 'FontSize', 14,'Location','northoutside','Orientation','horizontal')
end

figure (100)
hold on
grid on; xlim([0 t(end)])
for i = 1:na
plot(t,x{i}(1,:),'LineStyle','-','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_opt{i}(1,:),'--','linewidth',1)
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5','Ag6','Ag7','Ag8','Ag9','Ag10','Ag11','Ag12','Ag13','Ag14','Ag15','Ag16','Ag17','Ag18','Ag19','Ag20')
xlabel('Tempo [s]'); ylabel('x1')

figure (101)
hold on
grid on; xlim([0 t(end)])
for i =1:na
plot(t,x{i}(2,:),'LineStyle','-','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_opt{i}(2,:),'--k','linewidth',1)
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
xlabel('Tempo [s]'); ylabel('e_{12}')

subplot(3,1,2)
hold on
grid on; xlim([0 t(end)])
plot(t,e13,'--b','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('e_{13}')
subplot(3,1,3)
hold on
grid on; xlim([0 t(end)])
plot(t,e23,'--b','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('e_{23}')
% 
% f12 = abs(exp(1j*x{1}(2,:))-exp(1j*x{2}(2,:))); f13 = abs(exp(1j*x{1}(2,:))-exp(1j*x{3}(2,:))); f23 = abs(exp(1j*x{2}(2,:))-exp(1j*x{3}(2,:)));
% 
% figure (14)
% subplot(3,1,1)
% hold on
% grid on; xlim([0 t(end)])
% plot(t,f12,'--b','LineWidth',1.5); hold on;
% hold on;  box on;
% xlabel('Tempo [s]'); ylabel('f_{12}')
% 
% subplot(3,1,2)
% hold on
% grid on; xlim([0 t(end)])
% plot(t,f13,'--b','LineWidth',1.5); hold on;
% hold on;  box on;
% xlabel('Tempo [s]'); ylabel('f_{13}')
% subplot(3,1,3)
% hold on
% grid on; xlim([0 t(end)])
% plot(t,f23,'--b','LineWidth',1.5); hold on;
% hold on;  box on;
% xlabel('Tempo [s]'); ylabel('f_{23}')
% 
e = zeros(1,size(x{1},2));   % 1 x tempo

for i = 1:na-1
    for j = i+1:na
        e = e + sum(abs(exp(1j*x{i}(1,:))-exp(1j*x{j}(1,:))),1)+ sum(abs(exp(1j*x{i}(2,:))-exp(1j*x{j}(2,:))),1);
    end
end

% c1 = sum(u_opt{});

figure (130)
hold on
grid on; xlim([0 t(end)])
plot(t,e,'--r','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('Soma dos erros de estado')


figure (150)
hold on
grid on; 
for i =1:na
x1_min = (bx{i}(1)); x1_max = (-bx{i}(2));  x2_min = bx{i}(3);  x2_max = -bx{i}(4);  
x1_v = [x1_min, x1_max, x1_max, x1_min, x1_min]; x2_v = [x2_min, x2_min, x2_max, x2_max, x2_min];
fill(x1_v, x2_v, 'r', 'FaceAlpha', 0.2);

y{i} = C{i}*x{i};
plot(y{i}(1,:),y{i}(2,:),'x','LineStyle','-','LineWidth',1.5); hold on;
plot(y{i}(1,1),y{i}(2,2),'d','LineStyle','-','LineWidth',2);
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('x2')
