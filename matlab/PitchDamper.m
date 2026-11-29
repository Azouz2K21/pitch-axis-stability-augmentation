% Pitch damper on the linearised longitudinal model.
% Feeds pitch rate back to the elevator through a first-order actuator:
%     deltaE_cmd = Kq * Q,    actuator = 15 / (s + 15)
% Needs the Control System Toolbox (damp, ss, initial).

GetLinearizedModel                    % provides A_long and B_long (and clears first)

Kq  = 0.4;                            % elevator per unit pitch rate [s]
tau = 15;                             % actuator bandwidth [rad/s]
Be  = B_long(:,3);                    % elevator column

% Closed-loop states: [VT; alpha; theta; Q; deltaE]
A_cl = [A_long,          Be;
        0, 0, 0, tau*Kq, -tau];

disp('Open loop'),   damp(A_long)
disp('Closed loop'), damp(A_cl)

% Recovery from a 2 degree angle-of-attack disturbance
t  = 0:0.02:15;
x0 = [0; 2*pi/180; 0; 0];
y_open   = initial(ss(A_long, zeros(4,1), eye(4), 0), x0, t);
y_closed = initial(ss(A_cl, zeros(5,1), eye(5), 0), [x0; 0], t);

figure
subplot(2,1,1)
plot(t, y_open(:,2)*180/pi, t, y_closed(:,2)*180/pi), grid on
ylabel('\alpha [deg]'), legend('open loop', 'pitch damper')
subplot(2,1,2)
plot(t, y_open(:,4)*180/pi, t, y_closed(:,4)*180/pi), grid on
ylabel('q [deg/s]'), xlabel('time [s]')
