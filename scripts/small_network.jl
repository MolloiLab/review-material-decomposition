# A small neural network in plain Julia, used by generate_learning.jl and generate_learning_chest.jl.
#
# Every layer computes sums and then bends them: h = max(W x + b, 0) (Eq. 21). The last layer has no bend.

using Random: randn, randperm

struct Network
    W::Vector{Matrix{Float32}}
    b::Vector{Vector{Float32}}
end

function Network(sizes, rng)
    n = length(sizes) - 1
    start(l) = randn(rng, Float32, sizes[l + 1], sizes[l]) .* sqrt(2.0f0 / sizes[l])
    return Network([start(l) for l in 1:n], [zeros(Float32, sizes[l + 1]) for l in 1:n])
end

n_numbers(net::Network) = sum(length, net.W) + sum(length, net.b)

# The outputs of all layers for the examples in the columns of X.
function layers(net::Network, X)
    H = [X]
    n = length(net.W)
    for l in 1:n
        Z = net.W[l] * H[l] .+ net.b[l]
        push!(H, l < n ? max.(Z, 0.0f0) : Z)
    end
    return H
end
(net::Network)(X) = last(layers(net, X))

# Walk downhill on the squared errors of the examples (Eq. 22), with `n_batch` random examples per step. The steps follow Adam
# (Kingma and Ba, 2014), and they become shorter toward the end. One round uses every example once. `watch(step, net)` is called
# before the first step and after every step.
function train!(net::Network, X, T; n_round, n_batch, rate, rng, watch = (_, _) -> nothing)
    P = vcat(net.W, net.b)
    n = length(net.W)
    M, V = map(zero, P), map(zero, P)
    step, n_step = 0, n_round * (size(X, 2) ÷ n_batch)
    watch(0, net)
    for _ in 1:n_round
        order = randperm(rng, size(X, 2))
        for start in 1:n_batch:(length(order) - n_batch + 1)
            pick = view(order, start:(start + n_batch - 1))
            H = layers(net, X[:, pick])
            D = (2.0f0 / n_batch) .* (H[end] .- T[:, pick])
            step += 1
            r = Float32(rate) * 0.5f0 * (1.0f0 + cos(Float32(pi) * step / n_step))
            for l in n:-1:1
                # the slopes of the numbers of this layer, and the errors that go back to the layer before (chain rule)
                G = (D * H[l]', vec(sum(D; dims = 2)))
                l > 1 && (D = (net.W[l]' * D) .* (H[l] .> 0.0f0))
                for (q, g) in zip((l, n + l), G)
                    @. M[q] = 0.9f0 * M[q] + 0.1f0 * g
                    @. V[q] = 0.999f0 * V[q] + 0.001f0 * g^2
                    a, c = 1.0f0 - 0.9f0^step, 1.0f0 - 0.999f0^step
                    @. P[q] -= r * (M[q] / a) / (sqrt(V[q] / c) + 1.0f-8)
                end
            end
            watch(step, net)
        end
    end
    return net
end

# The inputs of an image network: one column per voxel, with the CT numbers of the square of voxels around it, in every image.
function squares(images, reach::Int)
    n_x, n_y = size(first(images))
    X = zeros(Float32, length(images) * (2 * reach + 1)^2, n_x * n_y)
    for j in 1:n_y, i in 1:n_x
        z = 0
        for im in images, b in (-reach):reach, a in (-reach):reach
            z += 1
            X[z, i + n_x * (j - 1)] = im[clamp(i + a, 1, n_x), clamp(j + b, 1, n_y)] / 300.0
        end
    end
    return X
end

# An image network gives four fractions per voxel: air, fat, contrast, and calcium. Each is divided by a typical size, so that a
# small fraction such as calcium counts as much as a large one. Water (or soft tissue) is the rest, so the sum is always 1.
const PARTS = (1, 2, 4, 5)
const TYPICAL = Float32[0.5, 0.3, 0.25, 0.05]
wanted(F) = Float32.(permutedims(reshape(F, :, 5))[collect(PARTS), :]) ./ TYPICAL
function image_maps(net::Network, images, reach::Int)
    n_x, n_y = size(first(images))
    out = net(squares(images, reach)) .* TYPICAL
    F = zeros(n_x, n_y, 5)
    for (q, m) in enumerate(PARTS)
        F[:, :, m] .= reshape(out[q, :], n_x, n_y)
    end
    F[:, :, 3] .= 1.0 .- dropdims(sum(F; dims = 3); dims = 3)
    return F
end
