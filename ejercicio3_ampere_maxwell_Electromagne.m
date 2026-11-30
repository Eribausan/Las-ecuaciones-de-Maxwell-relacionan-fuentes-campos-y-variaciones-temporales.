%% ============================================================
%%
% 
%  Ejercicio 3 - Ley de Ampere-Maxwell (forma diferencial)
%  Metodo: Uso de trapz o discretización equivalente, n×n puntos por cara en los casos de flujo
%  α = 0, 1, 2, 3 u 8 y n segmentos de arco en los casos de circulación
%  α = 4, 5, 6, 7 o 9.
%  Curso: Electromagnetismo - Tarea 4
%  ============================================================
%

clc;            % Limpia la ventana de comandos
clear;          % Elimina las variables del espacio de trabajo
close all;      % Cierra todas las figuras abiertas
%% 
% alfa=7 (Erik Bautista, 769)

alfa = 7; beta = 6; gamma = 9;
mu0 = 4*pi*1e-7; eps0 = 8.8541878128e-12; me = mu0*eps0;
c = 10 + gamma;                         % V/(m*s)
a = 0.20 + 0.01*beta;                   % m
Bphi = @(r) me*c*r/2;                   % T  (J = 0)

for n = [40 80]
    % 1) Circulacion de B por trapz sobre n segmentos de arco
    phi  = linspace(0,2*pi,n+1);
    circ = trapz(phi, Bphi(a)*a*ones(size(phi)));
    % 2) Flujo electrico: dPhiE/dt = integral de c dA = int c*2*pi*r dr
    r = linspace(0,a,n+1);
    dPhiE = trapz(r, c*2*pi*r);
    rhs = me*dPhiE;
    % 3) Rotacional por diferencias finitas en malla n x n
    x = linspace(-a,a,n); y = linspace(-a,a,n); [X,Y] = meshgrid(x,y);
    Bx = -me*c*Y/2;  By = me*c*X/2;
    dx = x(2)-x(1);  dy = y(2)-y(1);
    [~,dBydx] = gradient(By,dx,dy);  [dBxdy,~] = gradient(Bx,dx,dy);
    curlz = dBydx - dBxdy;
    fprintf('n=%d | circ=%.4e  mu0*eps0*dPhiE/dt=%.4e  err_rel=%.2e\n',n,circ,rhs,abs(circ-rhs)/rhs);
    fprintf('      curl_z num=%.4e  teorico mu0*eps0*c=%.4e  err_rel=%.2e\n',mean(curlz(:)),me*c,abs(mean(curlz(:))-me*c)/(me*c));
end
fprintf('B_phi(a)=%.4e T\n',Bphi(a));

% Grafica B_phi(r) y direccion de B alrededor de E(t)
rr = linspace(0,a,100);
figure; subplot(1,2,1); plot(rr,Bphi(rr)*1e17,'LineWidth',1.5); grid on;
xlabel('r (m)'); ylabel('B_\phi (x10^{-17} T)'); title('B_\phi(r) = \mu_0\epsilon_0 c r/2');
subplot(1,2,2); [Xq,Yq]=meshgrid(linspace(-a,a,11)); quiver(Xq,Yq,-Yq,Xq); axis equal;
title('Direccion de B (antihoraria) alrededor de E = ct k'); xlabel('x (m)'); ylabel('y (m)');