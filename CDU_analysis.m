% CDU_analysis.m : cold plate hand calculation + load step simulation
% Same equations as CDU_LoadStep.mo. Runs in MATLAB or GNU Octave.
1;
function [dx, Fcmd] = cdu(t, x, p)
  Ts = x(1); Tr = x(2); Fp = x(3); xI = x(4);
  if t < p.tstep, Q = p.Qlow; else, Q = p.Qhigh; end
  Ch = p.Fsec/60000*p.rho*p.cp;  Cc = Fp/60000*p.rhow*p.cpw;
  Cmin = min(Ch,Cc);  Cr = min(Cmin/max(Ch,Cc), 0.999);  NTU = p.UA/Cmin;
  ef = (1-exp(-NTU*(1-Cr)))/(1-Cr*exp(-NTU*(1-Cr)));
  Thx = Tr - ef*Cmin*(Tr-p.Tpri)/Ch;
  e = Ts - p.Tset;  u = xI + p.Kp*e;  Fcmd = min(max(u,p.Fmin),p.Fmax);
  dxI = p.Ki*e;
  if (u >= p.Fmax && e > 0) || (u <= p.Fmin && e < 0), dxI = 0; end
  dx = [Ch*(Thx-Ts)/(p.rho*p.V*p.cp); (Ch*(Ts-Tr)+Q)/(p.rho*p.V*p.cp); (Fcmd-Fp)/p.tau; dxI];
end

%% 1. Cold plate hand calculation 
q_chip = 1000; L = 0.05; W = 0.05;          % chip power W, size m
wc = 0.4e-3; wf = 0.4e-3; H = 3e-3; tb = 1e-3;  % channel, fin, height, base
rho = 1004; cp = 3995; mu = 1.07e-3; k = 0.495; k_cu = 390;
Tin = 45;
N = W/(wc+wf);                               % number of channels
Vdot = 1.2*(q_chip/1000)/60000;             % 1.2 L/min per kW
mdot = rho*Vdot;
dT = q_chip/(mdot*cp);
v = Vdot/(N*wc*H);
Dh = 2*wc*H/(wc+H);
Re = rho*v*Dh/mu;
Nu = 6.5;                                    % laminar, deep rectangular duct (approx.)
h = Nu*k/Dh;
m = sqrt(2*h/(k_cu*wf));  eta = tanh(m*H)/(m*H);
A = N*L*(wc + 2*H*eta);                      % effective wetted area (lid adiabatic)
Rth = 1/(h*A) + tb/(k_cu*L*W);
Tbase = Tin + dT/2 + q_chip*Rth;
fRe = 85;                                    % Darcy f*Re, deep rectangular duct (approx.)
dp = (fRe/Re)*(L/Dh)*rho*v^2/2;
fprintf('COLD PLATE: v=%.3f m/s  Re=%.0f  dT=%.2f K  h=%.0f W/m2K\n', v, Re, dT, h);
fprintf('            mean base temp=%.1f degC  channel dp=%.2f kPa\n', Tbase, dp/1000);

%% 2. Load step 50% -> 100%
p = struct('rho',1003.8,'cp',3995,'Fsec',690,'V',0.125,'rhow',990.3,'cpw',4180, ...
  'Tpri',41,'UA',108000,'Qlow',287500,'Qhigh',575000,'tstep',100,'Tset',45, ...
  'Kp',80,'Ki',4,'tau',5,'Fmin',100,'Fmax',1200);
% steady state at 50% load: find primary flow that holds Tsup = Tset
Ch = p.Fsec/60000*p.rho*p.cp;  Tr0 = p.Tset + p.Qlow/Ch;
resid = @(F) [1 0 0 0]*cdu(0, [p.Tset; Tr0; F; F], p);
F0 = fzero(resid, [200 1100]);
opt = odeset('RelTol',1e-7,'AbsTol',1e-7,'MaxStep',1);
[t1,x1] = ode45(@(t,x) cdu(t,x,p), [0 p.tstep-1e-6], [p.Tset; Tr0; F0; F0], opt);
[t2,x2] = ode45(@(t,x) cdu(t,x,p), [p.tstep 600], x1(end,:).', opt);
t = [t1; t2]; x = [x1; x2];
[Tmax, i] = max(x(:,1));
out = find(abs(x(:,1)-p.Tset) > 0.2);
fprintf('LOAD STEP:  primary flow %.0f -> %.0f L/min\n', F0, x(end,3));
fprintf('            peak supply temp %.2f degC at %.0f s\n', Tmax, t(i));
if ~isempty(out), fprintf('            within +/-0.2 K after %.0f s from the step\n', t(out(end))-p.tstep); end

figure('visible','on');
subplot(2,1,1); plot(t,x(:,1),t,x(:,2),'LineWidth',1.5); grid on;
ylabel('Temperature (degC)'); legend('Supply','Return','Location','east'); title('CDU load step 50% to 100%');
subplot(2,1,2); plot(t,x(:,3),'LineWidth',1.5); grid on; ylabel('Primary flow (L/min)'); xlabel('Time (s)');
print('-dpng','load_step.png');
