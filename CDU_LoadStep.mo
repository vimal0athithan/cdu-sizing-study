model CDU_LoadStep "Lumped CDU loop: load step 50 to 100 percent, PI control of primary flow"
  // Secondary loop (PG25)
  parameter Real rho = 1003.8 "kg/m3";
  parameter Real cp = 3995 "J/(kg.K)";
  parameter Real F_sec = 690 "Secondary flow, L/min";
  parameter Real V_sup = 0.125 "Supply side volume, m3";
  parameter Real V_ret = 0.125 "Return side volume, m3";
  // Primary loop (water)
  parameter Real rho_w = 990.3;
  parameter Real cp_w = 4180;
  parameter Real T_pri = 41 "Facility water supply, degC";
  // Heat exchanger
  parameter Real UA = 108000 "W/K (4500 W/m2K x 24 m2)";
  // Load
  parameter Real Q_low = 287500 "W";
  parameter Real Q_high = 575000 "W";
  parameter Real t_step = 100 "s";
  // Controller and valve
  parameter Real T_set = 45 "degC";
  parameter Real Kp = 80 "(L/min)/K";
  parameter Real Ki = 4 "(L/min)/(K.s)";
  parameter Real tau_v = 5 "Valve time constant, s";
  parameter Real F_min = 100;
  parameter Real F_max = 1200;

  Real T_sup(start = 45) "Secondary supply temperature";
  Real T_ret(start = 51) "Secondary return temperature";
  Real F_pri(start = 420) "Actual primary flow, L/min";
  Real xI(start = 420) "Integrator, L/min";
  Real Q, C_h, C_c, C_min, C_r, NTU, eff, Q_hx, e, u, F_cmd, T_hx_out, T_pri_out;
equation
  Q = if time < t_step then Q_low else Q_high;

  // Heat exchanger, counter-flow effectiveness-NTU
  C_h = F_sec/60000*rho*cp;
  C_c = F_pri/60000*rho_w*cp_w;
  C_min = min(C_h, C_c);
  C_r = min(C_min/max(C_h, C_c), 0.999);
  NTU = UA/C_min;
  eff = (1 - exp(-NTU*(1 - C_r)))/(1 - C_r*exp(-NTU*(1 - C_r)));
  Q_hx = eff*C_min*(T_ret - T_pri);
  T_hx_out = T_ret - Q_hx/C_h;
  T_pri_out = T_pri + Q_hx/C_c;

  // Coolant volumes (energy balance)
  rho*V_sup*cp*der(T_sup) = C_h*(T_hx_out - T_sup);
  rho*V_ret*cp*der(T_ret) = C_h*(T_sup - T_ret) + Q;

  // PI controller with anti-windup
  e = T_sup - T_set "Too hot means open the valve";
  u = xI + Kp*e;
  F_cmd = min(max(u, F_min), F_max);
  der(xI) = if (u >= F_max and e > 0) or (u <= F_min and e < 0) then 0 else Ki*e;
  tau_v*der(F_pri) = F_cmd - F_pri;
initial equation
  der(T_sup) = 0;
  der(T_ret) = 0;
  der(F_pri) = 0;
  der(xI) = 0;
  annotation (experiment(StopTime = 600, Interval = 0.5));
end CDU_LoadStep;
