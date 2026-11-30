# Mettre YARGLA-eHT en ligne

Ce dossier contient ce qu'il faut pour installer YARGLA-eHT sur un serveur Linux et l'ouvrir aux étudiants en
HTTPS. Sur un poste personnel, `scripts/eht-gui` n'écoute que sur 127.0.0.1 : personne d'autre ne peut l'atteindre.
Pour un usage en ligne, il faut :

1. un serveur Linux allumé en permanence ;
2. un nom de domaine et un certificat HTTPS ;
3. un proxy (nginx ou Apache) devant `eht-gui`, seul exposé à Internet ;
4. des réglages adaptés : cookie `Secure`, inscription restreinte, file d'attente des calculs ;
5. des sauvegardes, et une déclaration au délégué à la protection des données.

| Fichier | Rôle |
|---|---|
| `install.sh` | installe bind (YAeHMOP), compile `yargla-eht`, crée le Python et les dossiers de données ; fait un calcul d'essai |
| `yargla-eht.service` | service systemd : démarrage automatique, redémarrage en cas d'erreur, droits restreints |
| `yargla-eht.env.example` | réglages du service : inscription, code, calculs simultanés, contact |
| `nginx-yargla-eht.conf` | proxy HTTPS nginx, redirection HTTP → HTTPS, limite des tentatives de connexion |
| `apache-yargla-eht.conf` | même chose avec Apache ; connexion CAS de l'université en option |
| `sauvegarde.sh` | archive quotidienne des données, 14 archives gardées |
| `mise_a_jour.sh` | `git pull`, compilation, dépendances ; puis redémarrage du service |
| `demande_DSI.md` | modèle de demande de machine virtuelle à la DSI |

## 1. Choisir l'hébergement

| Option | Pour | Contre |
|---|---|---|
| **Machine virtuelle de l'université** (DSI, ou service informatique du laboratoire) — recommandé | nom en `…univ-xxx.fr`, certificat fourni, connexion CAS (identifiants de l'ENT) possible, données des étudiants hébergées par l'établissement (RGPD) | délai de la demande |
| Serveur loué (OVH, Scaleway, Hetzner : 5 à 10 € par mois) | rapide, on est administrateur | données d'étudiants chez un tiers, à déclarer au DPO ; maintenance à sa charge |
| Tunnel depuis un poste personnel (Cloudflare Tunnel, ngrok) | en ligne en dix minutes, pour une démonstration | le poste doit rester allumé ; à éviter pour un usage réel |

Les clusters de calcul (machines de type HPC) ne conviennent pas : ce ne sont pas des serveurs web exposés.

**Taille.** Un calcul eHT dure environ une seconde ; un balayage de Walsh, une à quelques secondes. Pour un groupe
de 30 étudiants, une machine de 4 cœurs, 8 Go de mémoire et 20 Go de disque suffit, sous Debian 12 ou Ubuntu 22.04
ou plus récent.

**À demander à la DSI** (modèle dans `demande_DSI.md`) : une VM Linux avec un accès SSH par clé, un nom
(ex. `yargla-eht.univ-poitiers.fr`), un certificat HTTPS, les ports 80 et 443 ouverts, et en option la connexion CAS.

## 2. Installer (utilisateur de service, sans root)

En root, une fois :

```bash
apt install build-essential gfortran cmake git python3-venv nginx      # ou apache2
useradd -m -s /bin/bash yargla
```

Puis sous l'utilisateur `yargla` :

```bash
sudo -iu yargla
git clone https://github.com/John-Akapulco/YARGLA-eHT ~/YARGLA-eHT
ADMIN=gfrapper ~/YARGLA-eHT/deploy/install.sh
```

`install.sh` fait, dans le HOME de `yargla` :

- **bind** : clone YAeHMOP au commit testé (`4ded45bb`) et le compile dans `~/codes/yaehmop` ;
- **YARGLA-eHT** : compile `yargla-eht` dans `~/YARGLA-eHT/bin` ;
- **Python** : crée `~/venv` avec ASE, pymatgen et spglib 2.6. Jamais spglib 2.7, qui donne des opérations de
  symétrie fausses ;
- **données** : crée `~/donnees/calculs` et `~/donnees/utilisateurs`, puis écrit `admins.txt` avec le login
  administrateur ;
- **essai** : lance un calcul de la chaîne H.

Le script est relançable : les étapes déjà faites sont sautées.

Le premier compte créé avec le login donné dans `ADMIN` est administrateur. On peut ajouter d'autres
administrateurs dans `~/donnees/utilisateurs/admins.txt`, un login par ligne.

## 3. Lancer le service

En root :

```bash
cp ~yargla/YARGLA-eHT/deploy/yargla-eht.env.example /etc/yargla-eht.env
chmod 600 /etc/yargla-eht.env && nano /etc/yargla-eht.env                  # code d'inscription, contact…
cp ~yargla/YARGLA-eHT/deploy/yargla-eht.service /etc/systemd/system/
systemctl daemon-reload && systemctl enable --now yargla-eht
systemctl status yargla-eht ; journalctl -u yargla-eht -f
```

Options d'`eht-gui` utiles en ligne :

| Option | Effet |
|---|---|
| `--https` | cookie de session `Secure`. Il est indispensable derrière HTTPS, mais empêche la connexion si l'on visite le site en HTTP simple |
| `--signup open\|code\|closed` | inscription libre, sur code ou fermée (réglage de départ). Le code est lu dans la variable `EHT_SIGNUP_CODE`, jamais sur la ligne de commande. Le mode et le code se changent ensuite dans la page d'administration, carte « Inscription des étudiants » ; ce choix est gardé dans `utilisateurs/inscription.json` et prime sur l'option |
| `--max-jobs N` | nombre de calculs simultanés (4 par défaut). Les suivants attendent, et le formulaire affiche « en attente ». Les balayages de Walsh sont limités à 2 à la fois |
| `--contact ADRESSE` | adresse affichée dans la page « Données personnelles » (`/confidentialite`, liée depuis l'accueil) |

Le service écoute sur `127.0.0.1:8765` seulement. Le fichier systemd le restreint : il ne peut écrire que dans
`~/donnees`, il a un `/tmp` privé et une mémoire limitée.

## 4. Proxy HTTPS

Le serveur intégré d'`eht-gui` (`http.server` de Python) ne doit pas être exposé directement : c'est le proxy
qui reçoit les visiteurs.

**nginx** (`nginx-yargla-eht.conf`) : remplacer le nom et les chemins du certificat, puis

```bash
cp nginx-yargla-eht.conf /etc/nginx/sites-available/yargla-eht
ln -s /etc/nginx/sites-available/yargla-eht /etc/nginx/sites-enabled/
certbot --nginx -d yargla-eht.exemple.fr          # si le certificat n'est pas fourni par la DSI
nginx -t && systemctl reload nginx
```

**Apache** (`apache-yargla-eht.conf`) : `a2enmod proxy proxy_http ssl headers`, puis `a2ensite yargla-eht`.

Points obligatoires, quel que soit le proxy :

- **transmettre l'en-tête `Host`** (`proxy_set_header Host $host` dans nginx, `ProxyPreserveHost On` dans Apache).
  `eht-gui` compare l'origine des requêtes à ce nom ; sans lui, toutes les actions (connexion, calculs) sont
  refusées ;
- **taille des envois limitée** à 6 Mo (les fichiers de structure font 5 Mo au plus) ;
- **délai de réponse d'au moins 300 s**, pour les balayages de Walsh ;
- **pare-feu** : seuls les ports 80, 443 et 22 (SSH par clé) sont ouverts.

La configuration nginx limite les tentatives de connexion à 10 par minute et par adresse IP ; `eht-gui`
ralentit en plus chaque mot de passe ou code faux (0,5 s).

**Accès réservé à l'université (facultatif).** Avec Apache et le module CAS de la DSI, décommenter le bloc
`<Location />` : seuls les titulaires d'un compte de l'établissement atteignent le site. Les comptes YARGLA-eHT
restent nécessaires pour les espaces personnels.

## 5. Inscription des étudiants

- **Sur code** (recommandé) : donner le code en séance, puis le changer ou passer en « fermée » une fois les
  comptes créés.
- **Fermée** : l'administrateur crée les comptes. Pour l'instant, il faut ouvrir l'inscription le temps de les
  créer.
- Les enseignants demandent leur statut depuis « Mon espace » ; l'administrateur valide la demande dans sa page.

## 6. Données personnelles (RGPD)

Le site garde, pour chaque compte :

- le nom, le prénom, la promotion et le login ;
- une empreinte du mot de passe (PBKDF2-SHA256 salé), jamais le mot de passe lui-même ;
- les fichiers et les calculs de l'utilisateur ;
- pour les enseignants, l'adresse et le message de leur demande.

Il n'y a ni cookie publicitaire ni mesure d'audience. La page `/confidentialite` le décrit aux utilisateurs.

À faire :

- **déclarer le traitement** au délégué à la protection des données (DPO) de l'établissement ;
- **fixer une durée de conservation**, par exemple la suppression des comptes en fin d'année universitaire. Dans
  la page d'administration, « Supprimer le compte » le place dans `utilisateurs/.corbeille/`, qu'il faut ensuite
  vider à la main ;
- **renseigner `CONTACT`** dans `/etc/yargla-eht.env`.

## 7. Exploitation

| Tâche | Commande |
|---|---|
| Journal | `journalctl -u yargla-eht -f` |
| Redémarrer | `systemctl restart yargla-eht` (déconnecte tout le monde : sessions en mémoire) |
| Mettre à jour | `sudo -iu yargla ~/YARGLA-eHT/deploy/mise_a_jour.sh`, puis `systemctl restart yargla-eht` |
| Sauvegarde | `crontab -e` de `yargla` : `30 2 * * * /home/yargla/YARGLA-eHT/deploy/sauvegarde.sh` ; copier aussi `~/sauvegardes` hors de la machine |
| Restaurer | arrêter le service, `tar -xzf yargla-eht_AAAAMMJJ_HHMM.tar.gz -C ~` (recrée `~/donnees`), redémarrer |

Mettre à jour en dehors des séances, et vérifier après chaque mise à jour qu'un calcul d'exemple aboutit.

## 8. Essai local de la configuration « en ligne »

Sur un poste de travail, sans proxy :

```bash
EHT_SIGNUP_CODE=essai scripts/eht-gui --signup code --max-jobs 1 --contact moi@exemple.fr
```

Sans `--https`, le cookie fonctionne en HTTP local. Avec `--https`, il faut passer par le proxy.
