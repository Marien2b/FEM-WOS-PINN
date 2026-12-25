#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <string>

// On résout le problème de la chaleur dans un carré unité avec des conditions aux limites de Dirichlet avec FEM.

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
    
    for (int t = 0; t < mesh.triangles.size(); t++){
        Triangle tri = mesh.triangles[t];
        const auto& [n1, n2, n3] = tri;

    }

    return 0;
}


