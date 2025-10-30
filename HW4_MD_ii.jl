using NLsolve, Plots

# Parameters
m = 1.0
k = 1.0
w = sqrt(k/m)
x0 = 1.0
v0 = 0.0
t0 = 0.0
nSteps = 1000

# Solve for A and phi
function equations!(F, vars)
    A, phi = vars
    F[1] = phi - (asin(v0 / (-A*w)) - w*t0)
    F[2] = A - (x0 / cos(w*t0 + phi))
end
sol = nlsolve(equations!, [1.0, 1.0])
A, phi = sol.zero

# Log-spaced timesteps
dts = 10 .^ range(-4, 0; length=15)
MSEs = zeros(length(dts))

# Loop over timesteps
for (j, dt) in enumerate(dts)
    x = zeros(nSteps)
    v = zeros(nSteps)
    t = zeros(nSteps)
    x[1] = x0
    v[1] = v0
    t[1] = t0
    x[2] = A * cos(w*(t0 + dt) + phi)

    for i in 2:nSteps-1
        x[i+1] = 2*x[i] - x[i-1] - (k/m)*x[i]*dt^2
        v[i+1] = v[i] + (-k*x[i] - k*x[i+1])/(2*m)*dt
        t[i+1] = t[i] + dt
    end

    x_exact = A .* cos.(w .* t .+ phi)
    MSEs[j] = sum((x .- x_exact).^2) / nSteps
end

# Plot MSE vs dt (log scale)
p1 = plot(dts, MSEs,
     marker=:circle,
     markerstrokecolor=:blue,
     markercolor=:white,
     lw=2,
     linestyle=:dash,
     xlabel="t",
     ylabel="MSE",
     xaxis=:log,
     yaxis=:log,
     grid=true,)
display(p1)
savefig(p1, "2.4 part ii.png")
