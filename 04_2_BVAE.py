import copy
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import TensorDataset, DataLoader
from torch_snippets import *
import random


SEED = 37
BATCH_SIZE = 32
LATENT_DIM = 20
MAX_EPOCHS = 500
PATIENCE = 20
KL_WARMUP_EPOCHS = 20

random.seed(SEED)
torch.manual_seed(SEED)

device = "cuda" if torch.cuda.is_available() else "cpu"
norm = ["qn", "npn", "tdmn", "z", "no"]
ac_fun = [nn.GELU(), nn.ReLU(), nn.Tanh()]
prcnt = list(range(0, 101, 10))

for norm in norm:
    for pcnt in prcnt:
        for act_fun in ac_fun:
            print(norm, pcnt, str(act_fun)[0:4])    
            counts = pd.read_parquet(f"./data/output_data/norm_df/train/train_{norm}_{pcnt}.parquet")

            counts.rename(counts["gene_name"], inplace=True)
            counts = counts.drop(columns=["gene_name"])
            counts_train = counts.T


            counts_test = pd.read_parquet(f"./data/output_data/norm_df/test/test_{norm}_{pcnt}.parquet")

            counts_test.rename(counts_test["gene_name"], inplace=True)
            counts_test = counts_test.drop(columns=["gene_name"])
            counts_test = counts_test.T

                
            counts_ten_train = torch.from_numpy(counts_train.to_numpy(copy=True)).float()
            counts_ten_test = torch.from_numpy(counts_test.to_numpy(copy=True)).float()

            train_ds = TensorDataset(counts_ten_train)
            test_ds = TensorDataset(counts_ten_test)

            train_loader = DataLoader(train_ds, batch_size=24, shuffle=True)
            test_loader = DataLoader(test_ds, batch_size=24, shuffle=False)


            class VAE(nn.Module):
                def __init__(self, input_dim, latent_dim=LATENT_DIM, hidden_deep=2000, hidden_sup=7500):
                    super().__init__()

                    self.encoder = nn.Sequential(
                        nn.Linear(input_dim, hidden_sup),
                        nn.LayerNorm(hidden_sup),
                        nn.GELU(),
                        nn.Linear(hidden_sup, hidden_deep),
                        nn.LayerNorm(hidden_deep),
                        nn.GELU(),
                    )
                    self.fc_mu = nn.Linear(hidden_deep, latent_dim)
                    self.fc_logvar = nn.Linear(hidden_deep, latent_dim)

                    self.decoder = nn.Sequential(
                        nn.Linear(latent_dim, hidden_deep),
                        nn.LayerNorm(hidden_deep),
                        nn.GELU(),
                        nn.Linear(hidden_deep, hidden_sup),
                        nn.LayerNorm(hidden_sup),
                        nn.GELU(),
                        nn.Linear(hidden_sup, input_dim)
                                        )

                def reparameterize(self, mu, logvar):
                    std = torch.exp(0.5 * logvar)
                    return mu + torch.randn_like(std) * std

                def forward(self, x, sample=True):
                    encoded = self.encoder(x)
                    mu = self.fc_mu(encoded)
                    logvar = self.fc_logvar(encoded)
                    z = self.reparameterize(mu, logvar) if sample else mu
                    return self.decoder(z), mu, logvar


            def vae_loss(recon_x, x, mu, logvar, beta=1.0):
                recon_loss = nn.functional.smooth_l1_loss(
                    recon_x, x, reduction="none"
                ).sum(dim=1).mean()
                kl_loss = -0.5 * (
                    1 + logvar - mu.pow(2) - logvar.exp()
                ).sum(dim=1).mean()
                return recon_loss + beta * kl_loss, recon_loss, kl_loss


            def run_epoch(loader, model, optimizer=None, beta=1.0):
                training = optimizer is not None
                model.train(training)
                totals = torch.zeros(3, dtype=torch.float64)
                sample_count = 0

                for (batch,) in loader:
                    batch = batch.to(device)
                    if training:
                        optimizer.zero_grad(set_to_none=True)

                    with torch.set_grad_enabled(training):
                        recon, mu, logvar = model(batch, sample=training)
                        loss, recon_loss, kl_loss = vae_loss(
                            recon, batch, mu, logvar, beta=beta
                        )
                        if training:
                            loss.backward()
                            optimizer.step()

                    batch_size = batch.size(0)
                    totals += torch.tensor(
                        [loss.item(), recon_loss.item(), kl_loss.item()],
                        dtype=torch.float64,
                    ) * batch_size
                    sample_count += batch_size

                return (totals / sample_count).tolist()


            model = VAE(input_dim=counts_ten_train.shape[1]).to(device)
            optimizer = optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-3)

            best_val_loss = float("inf")
            best_state = None
            epochs_without_improvement = 0

            for epoch in range(MAX_EPOCHS):
                beta = min(1.0, (epoch + 1) / KL_WARMUP_EPOCHS)
                train_loss, train_recon, train_kl = run_epoch(
                    train_loader, model, optimizer, beta=beta
                )
                val_loss, val_recon, val_kl = run_epoch(test_loader, model, beta=beta)

                print(
                    f"Epoch {epoch + 1:03d} | beta={beta:.2f} "
                    f"| train={train_loss:.2f} (recon={train_recon:.2f}, kl={train_kl:.2f}) "
                    f"| val={val_loss:.2f} (recon={val_recon:.2f}, kl={val_kl:.2f})"
                )

                if beta < 1.0:
                    continue

                if val_loss < best_val_loss:
                    best_val_loss = val_loss
                    best_state = copy.deepcopy(model.state_dict())
                    epochs_without_improvement = 0
                else:
                    epochs_without_improvement += 1
                    if epochs_without_improvement >= PATIENCE:
                        print(f"Early stopping after epoch {epoch + 1}.")
                        break

            if best_state is None:
                raise RuntimeError("Training did not produce a valid model checkpoint.")

            model.load_state_dict(best_state)
            model.eval()

            with torch.no_grad():
                _, mu_train, _ = model(counts_ten_train.to(device))
                _, mu_test, _ = model(counts_ten_test.to(device))
                Z_train = mu_train.cpu().numpy()
                Z_test = mu_test.cpu().numpy()

            print("Training latent space:", Z_train.shape)

            latent_cols = [f"latent_{i + 1}" for i in range(Z_train.shape[1])]
            Z_train_df = pd.DataFrame(
                Z_train,
                index=counts_train.index,
                columns=latent_cols,
            )

            Z_test_df = pd.DataFrame(
                Z_test,
                index=counts_test.index,
                columns=latent_cols
            )


            conc_df = pd.concat([Z_train_df, Z_test_df], ignore_index = False)

            conc_df = conc_df.rename_axis("sampleID").reset_index()

            conc_df.to_parquet(f"./results/ae_matrix/conc_{norm}_{pcnt}_{str(act_fun)[0:4]}_lat_BVAE.parquet")