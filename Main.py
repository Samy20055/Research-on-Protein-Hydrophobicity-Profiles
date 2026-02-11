


import gradio as gr #on importe Gradio pour l'interface
import matplotlib.pyplot as plt #importation de matplotlib pour tracer les graphqiues
import tempfile
import numpy as np
import os #permet de gerer les fichier

'''Fonction qui recupère un fichier PDB, extrait la séquence et convertit chaque acide aminé a 3 lettres en code a une lettre'''
def lecture_fichier_pdb(fichier_choisi): 
    dictionnaire_acides_amines={'ALA': 'A', 'ARG':'R', 'ASN': 'N', 'ASP':'D',
                                'CYS': 'C', 'GLN':'Q', 'GLU':'E', 'GLY':'G',
                                'HIS':'H', 'ILE':'I', 'LEU':'L', 'LYS':'K',
                                'MET':'M', 'PHE':'F', 'PRO':'P', 'SER':'S',
                                'THR':'T', 'TRP':'W','TYR':'Y', 'VAL':'V'} #dictionnaire comprenant tous les acides amines que l'on pourrait trouver avec leur code a 1 lettre respectif
    


    sequence=[] #initialisation sequence
    with open(fichier_choisi, 'r') as fichier: #ouverture fichier pdb en mode lecture
        lignes=fichier.readlines() #on lit toutes lignes du fichier
        sequence_acides_amines=[] #liste pour ssrokcer la séquence d'acides aminés
        aa=""

        for ligne in lignes: #on parcourt ligne par ligne
            if ligne.startswith("ATOM"): #on verifie si la ligne commence par ATOM, si c'est le cas la ligne comprend bien un acide aminé
          
                ligne_decoupee=ligne.split() #transformer une ligne de texte en liste de mots, séparés par des espaces
                acide_amine_correspondant=ligne_decoupee[3] #on recupere l'élément a la 4ème colonne contient le nom de l'acide aminé 

                if acide_amine_correspondant in dictionnaire_acides_amines: #on verifie si le nom de l'acide amine est dans le dictionnaire
                    aa=dictionnaire_acides_amines[acide_amine_correspondant] #on convertit en code a 1 lettre
                    sequence_acides_amines.append(aa) #on ajoute l'acide amine à la sequence finale

    return(sequence_acides_amines)


'''Fonction qui comprend les valeurs d'hydrophobicite pour les différentes échelles '''
def hydrophobicite(sequence,colonne):

    valeurs_hydrophobicite_possibles={
           'A': {'ILE': 1.38, 'F': 1.19, 'V': 1.08, 'L': 1.06,
              'W': 0.81, 'M': 0.64, 'A': 0.62, 'G': 0.48,
              'C': 0.29, 'Y': 0.26, 'P': 0.12, 'T': -0.05,
              'S': -0.18, 'H': -0.40, 'N': -0.78, 'E': -0.74,
              'Q': -0.85, 'D':-0.90, 'K': -1.5, 'R':-2.53},

           'B': {'ILE': 3.1, 'F': 2.5, 'V': 2.3, 'L': 2.2,
              'W': 1.5, 'M': 1.1, 'A': 1.0, 'G': 0.67,
              'C': 0.17, 'Y': 0.08, 'P': -0.29, 'T': -0.75,
              'S': -1.1, 'H': -1.7, 'N': -2.7, 'E': -2.6,
              'Q': -2.9, 'D':-3.0, 'K': -4.6, 'R':-7.5},

            'C': {'ILE': 4.5, 'F': 2.8, 'V': 4.2, 'L': 3.8,
              'W': -0.9, 'M': 1.9, 'A': 1.8, 'G': -0.4,
              'C': 2.5, 'Y': -1.3, 'P': -1.6, 'T': -0.7,
              'S': -0.8, 'H': -3.2, 'N': -3.5, 'E': -3.5,
              'Q': -3.5, 'D':-3.5, 'K': -3.9, 'R':-4.5},

            'D': {'ILE': 3.1, 'F': 3.7, 'V': 2.6, 'L': 2.8,
              'W': 1.9, 'M': 3.4, 'A': 1.6, 'G': 1.0,
              'C': 2.0, 'Y': -0.7, 'P': -0.2, 'T': 1.2,
              'S': 0.6, 'H': -3.0, 'N': -4.8, 'E': -8.2,
              'Q': -4.1, 'D':-9.2, 'K': -8.8, 'R':-12.3}} #4 dictionnaires contienant les valeurs d'hydrobicite
    
    valeurs_hydrophobicite=[]
    dictionnaire_valeurs=valeurs_hydrophobicite_possibles[colonne] #choisir une des echelles
    for aa in sequence:
        valeur=dictionnaire_valeurs.get(aa,0) #on recupère la valeur associée pour chaque acide aminé 
        valeurs_hydrophobicite.append(valeur)

    return valeurs_hydrophobicite
    
    
f="/Users/mouna.g/Downloads/AF-P29972-F1-model_v4.pdb"
sequence=lecture_fichier_pdb(f)
valeurs=hydrophobicite(sequence,'A')
print("Les acides aminés trouves dans la seqeunce sont", sequence)
print("Les valeurs d'hydrophobicite sont", valeurs)
    



def profil_hydrophobicite(fichier_final,colonne):
    sequence=lecture_fichier_pdb(fichier_final) #appel fonction pour lire la sequence
    vals=hydrophobicite(sequence,colonne) #appel fonction pour convertir en socores

    positions=list(range(1,len(sequence)+1))


    plt.figure(figsize=(14,5))
    plt.title("Profil d'hydrophobicité")
    plt.xlabel("Positions") #Nom de l'axe des abscisses
    plt.ylabel("Valeurs d'hydrophobicité") #Nom axe des ordonnées
    plt.plot(positions,vals, color='purple',linestyle='-', linewidth=1) #on trace la courbe violette
    plt.xlim(1,len(sequence)) #limites du graphe
    plt.ylim(min(vals)-3,max(vals)+3)
    
    plt.axhline(0,color='blue', linestyle='-', linewidth=1.5) #tracer la droite d'équation y=0

    step=max(1,len(sequence)//30) #pour ameliorer l'affichage, on n'affiche pas toutes les positions, pour eviter que les positions soient trop serrées
    plt.xticks(ticks=positions[::step],labels=positions[::step], fontsize=8,rotation=45) #si step=10 par ex, on place une graduation sur l'axe des abscisses tous les 10 acides aminés.

    
    sauvegarder=tempfile.NamedTemporaryFile(delete=False, suffix=".png") #fichier temporaire pour sauvegarder le graphique obtenu avec matplotlib
    plt.savefig(sauvegarder)
    plt.close()
    

    infos="Les pics positifs correspondent à des régions hydrophobes. \nLes pics negatifs correspondent à des régions hydrophiles."
    return sauvegarder.name,infos
   
'''Fonction pour l'interface avec Gradio'''
interface=gr.Interface(
        fn=profil_hydrophobicite, #fonction appelee dès que l'on submit sur l'interface
        inputs=[
            gr.File(label="Chosir un fichier en format pdb"), #pour chosir un fichier
            gr.Radio(choices=["A","B", "C", "D"], label="Choix colonne", value="A") #choix de colone
            ],
            outputs=[
                gr.Image(type="filepath", label="Profil"),
                gr.Textbox(label="Interprétations")
            ],
            title="Le profil d'hybrophobicité"

    )
interface.launch() #lancer l'interface
