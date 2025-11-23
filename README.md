# bicopter-control

This repo contains the MATLAB scripts I used while experimenting with controlling a small bicopter in simulation. 
I tried different controllers (PID, LQR, LQI, and LQG) to see how well the system could follow smooth, closed-curve trajectories and remain stable during basic disturbances.

I also added a simple payload-drop event (like dropping a small medicine/food packet) to check how the controller responds when the mass changes mid-flight. The idea was mainly to explore how a lightweight bicopter might behave in a very basic disaster-relief or emergency scenario.

## What's included
- Trajectory-tracking scripts  
- PID, LQR, LQI, and LQG controller versions  
- Disturbance tests (wind-like pushes)  
- Payload-drop simulation  
- Helper files for simple open-loop checks  

This isn't a polished project- just the simulation files I used while learning and testing how a bicopter behaves under different controllers and conditions.
