# Upload all six figure packages to one GitHub repository

Instructions checked against GitHub and Zenodo documentation on 2026-11-29.
No upload has been made for you. You do not need to use Terminal to upload.

## 1. Download and extract

Download `Manuscript_figures_repository.zip`. On a Mac, double-click it in
Finder and open the resulting `Manuscript_figures_repository` directory.
It contains `figure_1`, `figure_2`, `figure_3`, `figure_S1`, `figure_S2`,
`figure_S3`, and the root documentation/program files.

Do not upload the outer ZIP as the sole repository file. Upload the extracted
contents so readers can browse the code. Leave the `.json.gz` data inside the
figure folders compressed; the plotting programs read them directly.

## 2. Create a repository, or use the existing one

For a new repository:

1. Sign in at https://github.com .
2. Open https://github.com/new (or use **+ > New repository**).
3. Choose a name such as `manuscript-figure-code-and-data`.
4. Choose Public when ready to share the material, or Private while preparing it.
5. Leave automatic README, license, and .gitignore creation unchecked: supplied
   files already include the README and approved MIT license.
6. Click **Create repository**.

If you already uploaded Figures 1/S1/S2, you can use that same repository.
The corresponding folder names have been preserved. Upload the new folders
and the updated root files at the same paths; review any existing unrelated
files before changing them. No second repository is required.

Official guide:
https://docs.github.com/en/repositories/creating-and-managing-repositories/creating-a-new-repository

## 3. Upload the contents

1. On an empty repository page, choose **uploading an existing file**. Otherwise
   use **Add file > Upload files**.
2. In Finder, open the extracted directory, select its contents, and drag them
   into GitHub's upload area. Drag the six figure folders and root files, not
   only the enclosing folder. The top-level README should be at the repository
   root, beside the six figure folders.
3. Wait for the file list to finish loading. Confirm that the paths retain
   their folders, including the `data/` directories.
4. Enter a commit message such as
   `Add programs and data for Figures 1, 2, 3, S1, S2 and S3`.
5. Complete **Commit changes** or **Propose changes**. If a new branch/pull
   request is created, merge it into the repository's default branch.

GitHub's browser limit is 25 MiB per file and 100 files per upload. The
packaging report records the exact file count and largest file. If there are
more than 100 files, or the browser rejects one large batch, upload the root
files and `figure_1`, `figure_2`, `figure_3` first, then the three `figure_S*`
folders in a second upload. This still creates one repository and one eventual
release. All supplied data files fit the per-file limit; Git LFS is not needed.

Official guide:
https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository

## 4. Verify the upload

Open each of the six folders in GitHub and check for its README and program(s).
Check that the data files, numerical outputs, and figures are present. GitHub
need not preview `.json.gz` or `.npz` files for them to have uploaded correctly.

Optionally use **Code > Download ZIP**, extract that copy, and follow the root
README's installation commands. `python run_all.py` regenerates all outputs
and runs the numerical checks. This tests the uploaded repository itself.

## 5. Make a release for the manuscript

When the files are final, select **Releases > Create/Draft a new release**.
Create a new tag such as `v1.0.0` on the branch containing your files. Give it
a descriptive title, for example `Programs and data for all manuscript figures`,
and click **Publish release**. GitHub provides source archives for that tagged
version, including the data files committed inside the repository.

For later corrections, use a new release such as `v1.0.1`. Do not move an
already-published version tag to point at different scientific results.

Official guide:
https://docs.github.com/en/repositories/releasing-projects-on-github/managing-releases-in-a-repository

## Optional: one Zenodo DOI for all the code and data

Your data can remain in GitHub. To archive the entire release in Zenodo,
enable the repository **before publishing the GitHub release**:

1. In Zenodo, use your profile menu > **GitHub**.
2. Click **Sync now**, find the repository, and enable its toggle.
3. Prepare the correct title, author list, description, and license information.
   Distinguish MIT code, CC0 qubit data, digitized Colla data, and generated
   model results as documented in `CREDITS_AND_DATA.md`.
4. Publish the GitHub release. Wait for Zenodo to process it.
5. Review the Zenodo record and use its version-specific DOI when citing the
   exact manuscript code/data version.

If a release was published before the repository was enabled in Zenodo, make
a new tagged release after enabling it. No separate manual upload of the
experimental data is needed for the code-and-data release archive.

Official guides:
https://help.zenodo.org/docs/github/enable-repository/
https://help.zenodo.org/docs/github/archive-software/github-upload/
