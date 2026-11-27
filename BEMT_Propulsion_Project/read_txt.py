# -*- coding: utf-8 -*-
"""
Created on 2025

@author: Guillaume
"""

def read_txt(nom_fichier):
    # Ouvrir le fichier en mode lecture
    with open(nom_fichier, 'r') as fichier:
        # Lire toutes les lignes du fichier
        lignes = fichier.readlines()

    # Initialiser une liste pour stocker les données par colonnes
    colonnes = []
    # Parcourir chaque ligne du fichier
    for ligne in lignes[1:]:
        # Diviser la ligne en colonnes en utilisant l'espace comme délimiteur
        valeurs = ligne.split()
        # Ajouter les valeurs à la liste des colonnes
        colonnes.append(valeurs)

    colonnes_transposees =list(map(list, zip(*colonnes)))
    # Float conversion
    colonnes_transposees_float = []
    for ligne in colonnes_transposees:
        ligne_float = [float(element) for element in ligne]
        colonnes_transposees_float.append(ligne_float)
    
    return colonnes_transposees_float