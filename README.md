# Deterministic Packet Routing Algorithm
This repo contains a project for the Parallel Algorithms course of CEID Upatras.
It's an implementation of a deterministic packet routing algorithm that runs on 2D mesh, presented in "Introduction to Parallel Algorithms and Architectures: Arrays, Trees, Hypercubes", by F. Thomson Leighton.
It uses parallel Shearsort (with odd-column reversal to column-major order) in Phase 1 and greedy routing in Phase 2, running in 2√N + O((√N / q) log(√N / q)) steps with queue sizes of at most 2q - 1.
