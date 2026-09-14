%% Reproducao resultados Artigo Li2018 
clc;clear;
%close all;
%--------------------------------------------------------------------
% Load parametros
parametros_teste
options2 = odeset('Reltol',1e-6,'AbsTol',1e-6); %ode45

kend = 100;
custo = 0;
% Estados iniciais

% x(:,1) = (-1+2*rand(25,1)); % numeros aleatorios no intervalo -1 a 1

controller = mpc_controller_teste(A,B,N,Q,R,S,na,nx,nu,I_na,beta); % Cria o problema

for k = 1:kend
    input = x(:,k);

    % Solucao
    [sol, diagnostic] = controller(input);
    u_sol = sol(N+2:end-1);
    x_sol = sol(1:N+1);
    custoJk (:,k) = sol{end};

    % Opt
     u_opt(:,k) = u_sol{1};

    % Simulacao e evolucao dos estados
     x(:,k+1) = kron(I_na,A)*x(:,k)+kron(I_na,B)*u_opt(:,k);
    
custo = custo + (x(:,k))'*Q*(x(:,k))+(u_opt(:,k))'*R*(u_opt(:,k));
 
end

custoJ = sum(custoJk)

% tempo
t = 0.1*[0:kend];

%% Plots
figure (1)
hold on
grid on; xlim([0 t(end)])
plot(t(1:end-1),u_opt(1,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t(1:end-1),u_opt(3,:),'k','LineStyle',':','LineWidth',2);
plot(t(1:end-1),u_opt(5,:),'k','LineStyle',':','LineWidth',2)
plot(t(1:end-1),u_opt(7,:),'k','LineStyle',':','LineWidth',2)
plot(t(1:end-1),u_opt(9,:),'k','LineStyle',':','LineWidth',2)
hold on; box on;
xlabel('Tempo [s]'); ylabel('u1')
legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')

figure (2)
hold on
grid on; xlim([0 t(end)])
plot(t(1:end-1),u_opt(2,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t(1:end-1),u_opt(4,:),'k','LineStyle',':','LineWidth',2);
plot(t(1:end-1),u_opt(6,:),'k','LineStyle',':','LineWidth',2)
plot(t(1:end-1),u_opt(8,:),'k','LineStyle',':','LineWidth',2)
plot(t(1:end-1),u_opt(10,:),'k','LineStyle',':','LineWidth',2)
hold on; box on;
xlabel('Tempo [s]'); ylabel('u2')
legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')

figure (3)
hold on
grid on; xlim([0 t(end)])
hold on;
hold on; box on;
plot(t,x(1,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(6,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(11,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(16,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(21,:),'k','LineStyle',':','LineWidth',2); hold on;
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')
xlabel('Tempo [s]')
ylabel('x1')

figure (4)
hold on
grid on; xlim([0 t(end)])
hold on;
hold on; box on;
plot(t,x(2,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(7,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(12,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(17,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(22,:),'k','LineStyle',':','LineWidth',2); hold on;
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')
xlabel('Tempo [s]')
ylabel('x2')

figure (5)
hold on
hold on;
plot(t,x(3,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(8,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(13,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(18,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(23,:),'k','LineStyle',':','LineWidth',2); hold on;
hold on; box on;
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')
xlabel('Tempo [s]')
ylabel('x3')

figure (6)
hold on
grid on; xlim([0 t(end)])
hold on;
plot(t,x(4,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(9,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(14,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(19,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(24,:),'k','LineStyle',':','LineWidth',2); hold on;
hold on; box on;
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')
xlabel('Tempo [s]')
ylabel('x4')

figure (7)
hold on
grid on; xlim([0 t(end)])
hold on;
hold on; box on;
plot(t,x(5,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(10,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(15,:),'k','LineStyle',':','LineWidth',2); hold on;
plot(t,x(20,:),'k','LineStyle',':','LineWidth',2)
plot(t,x(25,:),'k','LineStyle',':','LineWidth',2); hold on;
hold on; box on; legend('Ag1', 'Ag2', 'Ag3','Ag4','Ag5')
xlabel('Tempo [s]')
ylabel('x5')


e = zeros(1,length(t));

for i = 1:na-1
    xi = x((i-1)*nx+1:i*nx,:);

    for j = i+1:na
        xj = x((j-1)*nx+1:j*nx,:);

        e = e + sum(abs(xi-xj),1);
    end
end
c = sum(u_opt);

figure (13)
hold on
grid on; xlim([0 t(end)])
plot(t,e,':k','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('Soma dos erros de estado')

figure (14)
hold on
grid on; xlim([0 t(end)])
plot(t(1:end-1),c,':k','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('Somatorio dos controles dos agentes')

figure (15)
hold on
grid on; 
plot (t(1:end-1),custoJk,'linewidth',2)
hold on; box on;
hold on;xlim([0 t(end)])
xlabel('Tempo [s]')
ylabel('Custo J')
legend(sprintf('MPC B: Custo J total = %2.f', custoJ))
hold on

xm = ((x(1:5,kend)+x(6:10,kend)+x(11:15,kend)+x(16:20,kend)+x(21:25,kend))/na);
e1 = vecnorm((x(1:5,:)-xm)); e2 = vecnorm((x(6:10,:)-xm)); e3 = vecnorm((x(11:15,:)-xm));
e4 = vecnorm((x(16:20,:)-xm)); e5 = vecnorm((x(21:25,:)-xm));

% xm = ((x(1:5,:)+x(6:10,:)+x(11:15,:)+x(16:20,:)+x(21:25,:))/na);
% e1 = sum(abs(x(1:5,:)-xm)); e2 = sum(abs(x(6:10,:)-xm)); e3 = sum(abs(x(11:15,:)-xm));
% e4 = sum(abs(x(16:20,:)-xm)); e5 = sum(abs(x(21:25,:)-xm));

figure (16)
subplot(5,1,1)
hold on
grid on; xlim([0 5])
plot(t,e1,':k','LineWidth',1.5); hold on;
hold on;  box on;
 ylabel('e_{1}')

subplot(5,1,2)
hold on
grid on; xlim([0 5])
plot(t,e2,':k','LineWidth',1.5); hold on;
hold on;  box on;
 ylabel('e_{2}')

subplot(5,1,3)
hold on
grid on; xlim([0 5])
plot(t,e3,':k','LineWidth',1.5); hold on;
hold on;  box on;
 ylabel('e_{3}')

subplot(5,1,4)
hold on
grid on; xlim([0 5])
plot(t,e4,':k','LineWidth',1.5); hold on;
hold on;  box on;
ylabel('e_{4}')

subplot(5,1,5)
hold on
grid on; xlim([0 5])
plot(t,e5,':k','LineWidth',1.5); hold on;
hold on;  box on;
xlabel('Tempo [s]'); ylabel('e_{5}')