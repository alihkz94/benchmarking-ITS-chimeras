# Publish to GitHub

Local repository is ready at:

- `/media/ali/HDD1/Leho_chimera/seq/chimera_analysis_github_repo`

## 1) Create a new empty GitHub repository

Create on GitHub web (no README/.gitignore/license), e.g.:

- `chimera-analysis-upset`

## 2) Push local repository

```bash
cd /media/ali/HDD1/Leho_chimera/seq/chimera_analysis_github_repo
git remote add origin git@github.com:alihkz94/chimera-analysis-upset.git
# or HTTPS:
# git remote add origin https://github.com/alihkz94/chimera-analysis-upset.git
git push -u origin master
```

## 3) Optional large-file archive

If large files are later added, zip first and commit the zip bundle.
