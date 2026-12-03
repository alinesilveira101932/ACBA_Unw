%% MPC - SEM ANTIUNWINDING - Usando YALMIP  - Heterogeneo
% Comparacao com o artigo Kohler2024 - Controle distribuido
% Nao eh uma reproducao dos resultador de Kohler2024, a metodologia do artigo 
% foi aplicada para o nosso sistema
% Autor: Aline Isabel
% Data: 09/11/2026

clc;clear;
close all;

%--------------------------------------------------------------------
% Load parametros
Parametros_yalmip
options2 = odeset('Reltol',1e-6,'AbsTol',1e-6); %ode45

tic
Time =  tic;

kend = 150;
sumSaidas = 0;

% Estados iniciais - Int Duplo - ocorre unw
x{1}(:,1) = [pi/3;10]; x{2}(:,1) = [pi/10;0]; x{3}(:,1) = [pi/3;-5];

% Step 1 - Inicializacao
for i = 1:na
    ysol{i}(:,1) = zeros(ny{i},1);
    controller{i} = mpc_controller(A{i},B{i},C{i},N,Q{i},R{i},P{i},bo{i},Oq{i},Sf{i},nx{i},nu{i},ny{i},Su{i},bu{i},Tx{i},Tu{i},nt{i},Ni{i},na,i); % Cria o problema
end


%Loop
for k = 1:kend

    % Solucao step 1
    % Inicial - primeira informacao disponivel

    for i = 1:na

    IndiceAgentes = i;
    
    input = {x{i}(:,k), ysol{1}, ysol{2}, ysol{3}};
    
    % Solucao
    [sol, diagnostics, ~, ~, controller{i}] = controller{i}{input};

    x_sol{i} = sol{1};
    u_sol{i} = sol{2};
    xbar_opt{i}(:,k) = sol{3};
    ybar_opt{i}(:,k) = sol{4};

    u_opt{i}(:,k) = u_sol{i}(:,1);

    % Comunicacao entre agentes - atualizacao de solucao
    ysol{i} = ybar_opt{i}(:,k);
    end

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
plot(t(1:end-1),u_opt{i},'g','LineStyle',':','LineWidth',2); hold on;
end
hold on; box on;
xlabel('Tempo [s]'); ylabel('u')


for i = 1:na
figure (i)
hold on
grid on; xlim([0 t(end)])
plot(t,x{i}(1,:),'g','LineStyle',':','Color',[0.85,0.33,0.10],'LineWidth',2); hold on;
plot(t,x{i}(2,:),'g','LineStyle',':','Color',[0.00,0.45,0.74],'LineWidth',2)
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
plot(t,x{i}(1,:),'g','LineStyle',':','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_opt{i}(1,:),'--','linewidth',1)
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5','Ag6','Ag7','Ag8','Ag9','Ag10','Ag11','Ag12','Ag13','Ag14','Ag15','Ag16','Ag17','Ag18','Ag19','Ag20')
xlabel('Tempo [s]'); ylabel('x1')

figure (101)
hold on
grid on; xlim([0 t(end)])
for i =1:na
plot(t,x{i}(2,:),'g','LineStyle',':','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_opt{i}(2,:),'--k','linewidth',1)
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('x2')


e12 = abs(exp(1j*x{1}(1,:))-exp(1j*x{2}(1,:))); e13 = abs(exp(1j*x{1}(1,:))-exp(1j*x{3}(1,:))); e23 = abs(exp(1j*x{2}(1,:))-exp(1j*x{3}(1,:)));

figure (13)
subplot(3,1,1)
hold on
grid on; xlim([0 t(end)])
plot(t,e12,'--g','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('e_{12}')

subplot(3,1,2)
hold on
grid on; xlim([0 t(end)])
plot(t,e13,'--g','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('e_{13}')
subplot(3,1,3)
hold on
grid on; xlim([0 t(end)])
plot(t,e23,'--g','LineWidth',1.5); hold on;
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
plot(t,e,'--g','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('Soma dos erros de estado')


figure (150)
hold on
grid on; 
for i =1:na
plot(t(:,1:end-1),ybar_opt{i}(1,:),'g','LineStyle',':','LineWidth',1.5); hold on;
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('x2')

figure (151)
hold on
grid on; 
for i =1:na
plot(t(:,1:end-1),ybar_opt{i}(1,:),'g','LineStyle',':','LineWidth',1.5); hold on;
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('ybar_opt')
