This Bayesian Convex Mixture Model clustering algorithm is a base for further research. It takes in data of any dimension and uses a double spike Dirichlet distribution
for optimal exemplar selection. Run time is high and needs optimisation. Further work would be to add an adaptive scaling variable which would be sampled for within
the Metropolis hastings step along with other parameters. I aim to revisit this work once my studies have finished.

The R file contains the main clustering algorithm, while the Python file contains the otimal transport side of the clustering and also produces plots.
