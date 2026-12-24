# Publish from Mac Terminal

Create a new empty GitHub repository called shearwave-composite-scattering. Leave the README, license and gitignore initialization options off. Download the ZIP into Downloads. Replace ACCOUNT, KEY_FILE and YOUR_EMAIL with the correct GitHub username, local SSH key filename and the email chosen for commits. Keep your private key on the Mac.

~~~bash
(
set -e
cd ~/Downloads
git clone --config core.sshCommand="ssh -i ~/.ssh/KEY_FILE -o IdentitiesOnly=yes" git@github.com:ACCOUNT/shearwave-composite-scattering.git
cd shearwave-composite-scattering
if git rev-parse --verify HEAD >/dev/null 2>&1
then
  echo "Repository already has commits. Stopping."
  exit 1
fi
git config user.name "ACCOUNT"
git config user.email "YOUR_EMAIL"
unzip ../ShearWave_Python.zip
git add .
git status --short
)
~~~

Review the paths. The NumPy files belong in results/fields. Commit the extracted tree without the ZIP. Keep the study assumptions and AI assistance statement visible. Run the following commands after checking the target account and project.

~~~bash
cd ~/Downloads/shearwave-composite-scattering && git commit -m "Simulate shear-wave scattering and test time-window sensitivity" && git push -u origin HEAD:main
~~~

Open the Actions tab to see whether the remote tests have passed. A check of the manifest on the Mac is also available via python3 manifest.py results --check.
