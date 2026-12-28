# Edges from a bad diamond I are renumbered in quartet networks, to the hybrid number followed by 1 or 2.
# Here the hybrid node has number 1, and the network also has two other edges numbered 11 and 12 (to D and E).
@testset "bad diamond I: score consistent when edge numbers collide" begin
truenet = "(((#H1:0.5::0.3,A:1.0):0.5,((B:1.0)#H1:0.5::0.7,C:1.0):0.5):1.0,F:1.0,(G:1.0,(D:1.0,E:1.0):1.0):1.0);"
start   = "(((#H1:0.8::0.3,A:1.0):0.8,((B:1.0)#H1:0.8::0.7,C:1.0):0.8):0.3,F:1.0,(G:1.0,(D:1.0,E:1.0):0.3):0.3);"
net0 = readnewicklevel1(truenet)
@test isBadDiamondI(net0.hybrid[1])
@test net0.hybrid[1].number == 1
@test all(num -> any(e -> e.number == num, net0.edge), (11,12))
taxa = ["A","B","C","D","E","F","G"]
d = DataCF([SNaQ.Quartet(1, taxa[[i,j,k,l]], [1/3,1/3,1/3]) for i in 1:4 for j in i+1:5 for k in j+1:6 for l in k+1:7])
topologyQpseudolik!(readnewick(truenet), d)
for q in d.quartet  q.obsCF = copy(q.qnet.expCF)  end # perfect data for truenet
net = topologymaxQpseudolik!(readnewick(start), d)
storedscore = loglik(net)
@test storedscore ≈ topologyQpseudolik!(net, d) rtol=1e-6
@test storedscore < 0.02
end
