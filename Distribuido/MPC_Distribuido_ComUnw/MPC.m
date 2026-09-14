%% MPC - Usando YALMIP - com anti Unwinding - Heterogeneo
% Comparacao com o artigo Hirche2020 - Controle distribuido
% Autor: Aline Isabel
% Data: 09/09/2026
clc;clear;
% close all;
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
    rsol{i}(:,1) = zeros(ny{i},1);
    controller{i} = mpc_controller(A{i},B{i},C{i},N,Q{i},R{i},P{i},bo{i},Oq{i},Sf{i},nx{i},nu{i},ny{i},Su{i},bu{i},Tx{i},Tu{i},nt{i},Ay,by,Ni{i},na,i); % Cria o problema
end


%Loop
for k = 1:kend

    % Check Step 2
    if k~=1
    
        for i = 1:na
            sumSaidas = 0;
            for j = 1: size(Ni{i},1)
                sumSaidas = sumSaidas + (rbar_opt{i}(:,k-1)-rbar_opt{(Ni{i}(j))}(:,k-1))'*(rbar_opt{i}(:,k-1)-rbar_opt{(Ni{i}(j))}(:,k-1));
            end
        check1 = sqrt(x{i}(:,k-1)-xbar_opt{i}(:,k-1))'*Q{i}*(x{i}(:,k-1)-xbar_opt{i}(:,k-1));
        check2 = gamma{i}*sumSaidas;
       
            if check1 < check2
                contador{i}(:,k) = 0;
                dif = 0;
                    for j = 1:size(Ni{i},1)
                    dif = dif + (rbar_opt{Ni{i}(j)}(:,k-1) - rbar_opt{i}(:,k-1));
                    end
                rsol{i}(:,k) = rbar_opt{i}(:,k-1) + epsilon{i}*dif;                
            else
                contador{i}(:,k) = 1;
                rsol{i}(:,k) = rbar_opt{i}(:,k-1);
            end
        end
    end

    % Solucao step 3
    % Inicial - primeira informacao disponivel

    for i = 1:na

    IndiceAgentes = i;
    
    input = {x{i}(:,k), rsol{1}(:,k), rsol{2}(:,k), rsol{3}(:,k)};
    
    % Solucao
    [sol, diagnostics,~,~,controller{i}] = controller{i}{input};

    x_sol{i} = sol{1};
    u_sol{i} = sol{2};
    xbar_opt{i}(:,k) = sol{3};
    rbar_opt{i}(:,k) = sol{4};
    v_opt{i}(:,k) = sol{5};
    YBAR_opt{i}(:,k) = sol{6};

    u_opt{i}(:,k) = u_sol{i}(:,1);

    % Comunicacao entre agentes - atualizacao de solucao
    rsol{i}(:,k) = rbar_opt{i}(:,k);
    YSOL{i}(:,k) =  YBAR_opt{i}(:,k);
    end

    % Aplicar controle step 4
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
plot(t(1:end-1),u_opt{i},'r','LineStyle','-','LineWidth',2); hold on;
end
hold on; box on;
xlabel('Tempo [s]'); ylabel('u')


for i = 1:na
figure (i)
hold on
grid on; xlim([0 t(end)])
plot(t,x{i}(1,:),'r','LineStyle','-','Color',[0.85,0.33,0.10],'LineWidth',2); hold on;
plot(t,x{i}(2,:),'r','LineStyle','-','Color',[0.00,0.45,0.74],'LineWidth',2)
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
plot(t,x{i}(1,:),'r','LineStyle','-','LineWidth',2); hold on;
stairs(t(1:end-1),xbar_opt{i}(1,:),'--','linewidth',1)
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5','Ag6','Ag7','Ag8','Ag9','Ag10','Ag11','Ag12','Ag13','Ag14','Ag15','Ag16','Ag17','Ag18','Ag19','Ag20')
xlabel('Tempo [s]'); ylabel('x1')

figure (101)
hold on
grid on; xlim([0 t(end)])
for i =1:na
plot(t,x{i}(2,:),'r','LineStyle','-','LineWidth',2); hold on;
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
plot(t(:,1:end-1),rbar_opt{i}(1,:),'r','LineStyle','-','LineWidth',1.5); hold on;
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('rbar')

figure (151)
hold on
grid on; 
for i =1:na
plot(t(:,1:end-1),rsol{i}(1,:),'r','LineStyle','-','LineWidth',1.5); hold on;
end
hold on; box on; legend('Ag1', 'Ag2', 'Ag3')
xlabel('Tempo [s]'); ylabel('rsol')
