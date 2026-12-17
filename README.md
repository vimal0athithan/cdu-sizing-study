# CDU sizing and load step study (575 kW)

A student study of a coolant distribution unit for direct-to-chip cooling, using the public
data sheet of the nVent RackChiller CDU800 as the design case. Not affiliated with nVent.

## Files
- `CDU_sizing_575kW.xlsx` - coolant flow, heat exchanger, pressure drop, pump operating point, test plan, DFMEA
- `CDU_analysis.m` - cold plate hand calculation and load step (MATLAB R2024b)
- `CDU_LoadStep.mo` - the same load step model in OpenModelica

## Result
Load goes from 50 % to 100 %. Primary water flow rises from 486 to 872 L/min.
Supply temperature peaks at about 46.2 degC and returns to 45 degC.
MATLAB and Modelica give matching results.

![Load step](results/load_step.png)

## Limits
Pump curve, component pressure drops and coolant volumes are assumed. Heat exchanger U is constant.
No test data, so the model is not validated against hardware.

![Modelica result](results/modelica.png)
