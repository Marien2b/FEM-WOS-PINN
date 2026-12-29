#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <string>
#include <array>
#include <Eigen/Dense>

// pour compiler : g++ EquaChaleur.cpp -I./eigen-5.0.1/eigen-5.0.1 -O2 -o fem.exe


// On résout l'équation de la chaleur dans un carré unité avec des conditions aux limites de Dirichlet avec FEM.
// On essaye d'adopter une architecture de code qui pourrait être réutilisée pour d'autres équations aux dérivées partielles.

struct Nodes{
    double x;
    double y;
    bool isBoundary;
    double value;
};
struct Triangle{
    int node1;
    int node2;
    int node3;
};
struct maillage{
    std::vector<Nodes> nodes;
    std::vector<Triangle> triangles;
    int Nx; // Nombre de noeuds dans la direction x
    int Ny; // Nombre de noeuds dans la direction y

};

maillage creer_maillage(int Nx, int Ny) {
    if (Nx < 2 || Ny < 2) {
        throw std::invalid_argument("Nx et Ny doivent etre >= 2");
    }

    maillage mesh;
    mesh.Nx = Nx;
    mesh.Ny = Ny;
    mesh.nodes.resize(static_cast<std::size_t>(Nx) * Ny);
    mesh.triangles.resize(static_cast<std::size_t>(Nx - 1) * (Ny - 1) * 2);

    double dx = 1.0 / (Nx - 1);
    double dy = 1.0 / (Ny - 1);

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            int index = j * Nx + i;
            mesh.nodes[index].x = i * dx; // conversion en coordonnées réelles entre 0 et 1
            mesh.nodes[index].y = j * dy; // conversion en coordonnées réelles entre 0 et 1
            mesh.nodes[index].isBoundary = (i == 0 || i == Nx - 1 || j == 0 || j == Ny - 1);
            mesh.nodes[index].value = 0.0;
        }
    }

    for (int i = 0; i < Nx - 1; ++i) {
        for (int j = 0; j < Ny - 1; ++j) {
            int index = j * (Nx - 1) + i;
            mesh.triangles[index * 2] = {j * Nx + i, j * Nx + (i + 1), (j + 1) * Nx + i}; // Triangle inférieur gauche, coordonées non réelles
            mesh.triangles[index * 2 + 1] = {j * Nx + (i + 1), (j + 1) * Nx + (i + 1), (j + 1) * Nx + i}; // Triangle supérieur droit, coordonées non réelles
        }
    }

    return mesh;
}

int main(){
    int Nx = 3;
    int Ny = 3;
    
    maillage mesh = creer_maillage(Nx, Ny);
    std::cout << "Maillage cree avec " << mesh.nodes.size() << " noeuds et " << mesh.triangles.size() << " triangles." << std::endl;
    int N = Nx * Ny;
    std::vector<std::vector<double>> K_global(
        N, std::vector<double>(N, 0.0)
        );
    std::vector<double> F_global(N, 0.0);
    

    for (int t = 0; t < mesh.triangles.size(); t++){
        Triangle tri = mesh.triangles[t];
        const auto& [n1, n2, n3] = tri;
        double det = (mesh.nodes[n2].x - mesh.nodes[n1].x) * (mesh.nodes[n3].y - mesh.nodes[n1].y) - (mesh.nodes[n3].x - mesh.nodes[n1].x) * (mesh.nodes[n2].y - mesh.nodes[n1].y);
        double area = std::abs(det) / 2.0;
        std::vector<double> grad1 = {
            (1 / det) * (mesh.nodes[n2].y - mesh.nodes[n3].y),
            (1 / det) * (mesh.nodes[n3].x - mesh.nodes[n2].x)
        };
        std::vector<double> grad2 = {
            (1 / det) * (mesh.nodes[n3].y - mesh.nodes[n1].y),
            (1 / det) * (mesh.nodes[n1].x - mesh.nodes[n3].x)
        };
        std::vector<double> grad3 = {
            (1 / det) * (mesh.nodes[n1].y - mesh.nodes[n2].y),
            (1 / det) * (mesh.nodes[n2].x - mesh.nodes[n1].x)
        };
        std::vector<std::vector<double>> grads = {
            grad1, grad2, grad3
        };
        int node[3] = {n1, n2, n3};

    
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                double K_loc = area * (
                grads[a][0] * grads[b][0] +
                grads[a][1] * grads[b][1]
                ); // grad[a][0] = phi_a_x, grad[a][1] = phi_a_y grad[b][0] = phi_b_x, grad[b][1] = phi_b_y
                K_global[node[a]][node[b]] += K_loc;
            }
        }
    }

    for (int i = 0; i < N; ++i) {
        if (mesh.nodes[i].isBoundary) {
            K_global[i][i] = 1.0;
            for (int j = 0; j < N; ++j) {
                if (j != i) {
                    K_global[i][j] = 0.0;
                }
            } 
            double x = mesh.nodes[i].x;
            double y = mesh.nodes[i].y;
            F_global[i] = x * x - y * y; // Exemple de condition aux limites Dirichlet : u(x,y) = x^2 - y^2 sur le bord

        }
    }
    std::cout << "Matrice globale K:" << std::endl;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            std::cout << K_global[i][j] << " ";
        }
        std::cout << std::endl;
    }

    Eigen::MatrixXd K_eigen(N, N);
    Eigen::VectorXd F_eigen(N); 

    for (int i = 0; i < N; i++) {
        F_eigen(i) = F_global[i];
        for (int j = 0; j < N; j++) {
            K_eigen(i, j) = K_global[i][j];
        }
    }
    Eigen::VectorXd U = K_eigen.partialPivLu().solve(F_eigen);
    std::cout << "Solution U:" << std::endl;
    for (int i = 0; i < N; i++) {
        std::cout << U(i) << " ";
    }
    std::cout << std::endl;

    for (int i = 0; i < N; ++i) {
    mesh.nodes[i].value = U(i);
}
return 0;
}


