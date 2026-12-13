from fractions import Fraction as Q

mass = Q(1429, 100)
mean = mass / 5
delta = Q(1, 140)
epsilon = delta**2
assert epsilon == Q(1, 19600)
x_min = Q(289, 1000)
assert mean - Q(71, 125) - 2 - 2 * epsilon > x_min
r = Q(537, 1000)
assert r**2 < x_min
r5 = Q(559, 250)
assert r5**2 < 5
assert Q(5, 8) * Q(71, 125)**2 < Q(9, 20)**2

trace_deficit = mean - 2 - 2 * epsilon
mixed_dilation = (1 + 3 * delta / 8)**2 - 1
head_charge = (1 + epsilon / mixed_dilation) / (1 - epsilon / 2)
mixed_error = 4 * (mixed_dilation + (1 - x_min + mixed_dilation) * (head_charge - 1))
mixed_error += 29 * epsilon
upper = 10 * (3 - mean)**2 + 2 * mixed_error + Q(36, 5) * delta + 36 * epsilon

constant = mass - 20 + 2 * r5 - 4 * delta - 12 * epsilon
assert trace_deficit > x_min
derivative_lower = constant + 6 * r - 2 * x_min - Q(5, 4) * (trace_deficit - x_min)
lower = x_min * (constant + 4 * r - x_min) + Q(5, 8) * (trace_deficit - x_min)**2
assert derivative_lower > Q(33, 50)
assert lower > Q(373, 1000) > Q(356, 1000) > upper

print("spectral width", epsilon)
print("strict lower", lower)
print("strict upper", upper)
