read -p "Enter directory path: " user_dir
read -p "Download? Yes, No" down

Rscript ./scripts/00_download_prepro.R "$user_dir" "$down"
