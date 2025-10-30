#MD Simulation of 1D Harmonic Oscillator using Verlet Algorithm
using NLsolve
using Plots

#Parameters
m = 1.0
k = 1.0
dt = 0.1     #time step (s)
nSteps = 100 #number of simulation steps
w = sqrt(k/m)

#Initial conditions
x0 = 1.0
v0 = 0.0
t0 = 0

#Preallocate arrays
x = zeros(nSteps)
v = zeros(nSteps)
t = zeros(nSteps)
KE = zeros(nSteps) #Kinetic energy
PE = zeros(nSteps) #Potential energy
TE = zeros(nSteps) #Total Energy

#Initialize
x[1] = x0
v[1] = v0
# Solve for amplitude A and phase phi (as in your code)
function equations!(F, vars)
    A, phi = vars
    F[1] = phi - (asin(v0 / (-A*w)) - w*t0)
    F[2] = A - (x0 / cos(w*t0 + phi))
end
sol = nlsolve(equations!, [1.0, 1.0])
A, phi = sol.zero


x[2] = A*cos(w*(t0+dt)+phi)

#Verlet Loop
for i in 2:nSteps-1   # apparently fn = -k*x[i] made it work
    x[i+1] = (2*x[i] - (k/m) * x[i] * dt^2) - x[i-1]
    v[i+1] = v[i]+(-k*x[i] - k*x[i+1])/(2*m)*dt
    t[i+1] = t[i] + dt

    KE[i] = 0.5 * m * v[i]^2
    PE[i] = 0.5 * k * x[i]^2
    TE[i] = KE[i]+PE[i]
end

t_full = 0:dt:(nSteps-1)*dt
x_exact = A * cos.(w .* t_full .+ phi)
v_exact = -A * w * sin.(w.*t.+phi)

p1 = plot(t_full, x_exact, label="exact x(t)", lw=3, grid=true)
plot!(t, x, label="Verlet simulation x", seriestype=:scatter, marker=:circle, xlabel = "t", ylabel = "x")  # overlay numerical

p2 = plot(t_full, v_exact, label="exact v(t)", lw=3, grid=true)
plot!(t, v, label="Verlet simulation v", seriestype=:scatter, marker=:circle, xlabel = "t", ylabel = "v")  # overlay numerical

p3 = plot(p1, p2, layout=(2,1))
display(p3)
savefig(p3, "2.4 part i.png")