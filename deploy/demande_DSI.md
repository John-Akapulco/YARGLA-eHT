# Demande de machine virtuelle : YARGLA-eHT

**Objet :** hébergement d'un service web d'enseignement (chimie théorique, méthode de Hückel étendue)

Bonjour,

Je souhaite mettre en ligne pour mes étudiants (L3, master) **YARGLA-eHT**, un environnement web d'enseignement
des interactions orbitalaires. Les étudiants y construisent des molécules et des solides, et le serveur lance des
calculs de Hückel étendu de quelques secondes. Le code est libre (licence BSD) :
https://github.com/John-Akapulco/YARGLA-eHT.

**Besoins**

- une machine virtuelle Linux (Debian 12 ou Ubuntu 22.04 ou plus récent) : 4 vCPU, 8 Go de mémoire, 20 Go de disque ;
- un accès SSH par clé pour un compte administrateur (installation et mises à jour) ;
- un nom, par exemple `yargla-eht.univ-poitiers.fr`, avec un certificat HTTPS ;
- les ports 80 et 443 ouverts depuis l'extérieur (ou au moins depuis le réseau de l'université et le VPN) ;
- en option : la protection par CAS (`mod_auth_cas`), pour réserver l'accès aux comptes de l'université ;
- en option : l'inscription du dossier `/home/yargla/donnees` au service de sauvegarde.

**Fonctionnement**

- Le service tourne sous un utilisateur dédié, sans droits root, derrière Apache ou nginx en proxy inverse.
- Il n'écoute que sur `127.0.0.1`. La configuration est fournie dans le dossier `deploy/` du dépôt.
- Aucune base de données externe ; aucun envoi de courriel par le serveur.

**Données personnelles.** Comptes des étudiants : nom, prénom, promotion, identifiant, empreinte du mot de passe,
fichiers de calcul. Ils sont supprimés en fin d'année universitaire. Je fais la déclaration auprès du DPO.

Je reste disponible pour en parler.

Cordialement,

Gilles Frapper, professeur des universités, IC2MP (UMR 7285 CNRS – Université de Poitiers)
