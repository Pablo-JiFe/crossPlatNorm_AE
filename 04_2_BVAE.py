import copy
import math
import os
import random
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import TensorDataset, DataLoader
from torch_snippets import *

SEED = 37
BATCH_SIZE = 24
LATENT_DIM = 20
MAX_EPOCHS = 500
PATIENCE = 10
KL_WARMUP_EPOCHS = 20

random.seed(SEED)
torch.manual_seed(SEED)
if torch.cuda.is_available():
    torch.cuda.manual_seed_all(SEED)

device = "cuda" if torch.cuda.is_available() else "cpu"
norm_list = ["qn", "npn", "tdmn", "z", "no"]
ac_fun = [nn.GELU(), nn.ReLU(), nn.Tanh()]
prcnt = [(x - 1) / (4 - 1) for x in range(1, 5)]
prcnt = [round(x, 2) for x in prcnt]
prcnt = [int(x) if x in (0.0, 1.0) else x for x in prcnt]


os.makedirs("./results/ae_matrix", exist_ok=True)


class VAE(nn.Module):
    def __init__(
        self,
        input_dim,
        act_fun,
        latent_dim=LATENT_DIM,
        hidden_deep=250,
        hidden_sup=5000,
    ):
        super().__init__()

        self.encoder = nn.Sequential(
            nn.Linear(input_dim, hidden_sup),
            nn.LayerNorm(hidden_sup),
            copy.deepcopy(act_fun),
            nn.Linear(hidden_sup, hidden_deep),
            nn.LayerNorm(hidden_deep),
            copy.deepcopy(act_fun),
        )
        self.fc_mu = nn.Linear(hidden_deep, latent_dim)
        self.fc_logvar = nn.Linear(hidden_deep, latent_dim)

        self.decoder = nn.Sequential(
            nn.Linear(latent_dim, hidden_deep),
            nn.LayerNorm(hidden_deep),
            copy.deepcopy(act_fun),
            nn.Linear(hidden_deep, hidden_sup),
            nn.LayerNorm(hidden_sup),
            copy.deepcopy(act_fun),
            nn.Linear(hidden_sup, input_dim),
        )

    def reparameterize(self, mu, logvar):
        logvar = torch.clamp(logvar, -20.0, 20.0)
        std = torch.exp(0.5 * logvar)
        return mu + torch.randn_like(std) * std

    def forward(self, x, sample=True):
        encoded = self.encoder(x)
        mu = self.fc_mu(encoded)
        logvar = torch.clamp(self.fc_logvar(encoded), -20.0, 20.0)
        z = self.reparameterize(mu, logvar) if sample else mu
        return self.decoder(z), mu, logvar


def vae_loss(recon_x, x, mu, logvar, beta=1.0):
    recon_loss = (
        nn.functional.smooth_l1_loss(recon_x, x, reduction="none")
        .sum(dim=1)
        .mean()
    )
    kl_loss = (
        -0.5 * (1.0 + logvar - mu.pow(2) - logvar.exp()).sum(dim=1).mean()
    )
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
                torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
                optimizer.step()

        batch_size = batch.size(0)
        totals += (
            torch.tensor(
                [loss.item(), recon_loss.item(), kl_loss.item()],
                dtype=torch.float64,
            )
            * batch_size
        )
        sample_count += batch_size

    return (totals / max(sample_count, 1)).tolist()


for norm in norm_list:
    for pcnt in prcnt:
        if pcnt in (0, 1):
            dbl = "single"
        else:
            dbl = "double"
        for act_fun in ac_fun:
            act_name = str(act_fun)[:4]
            print(norm, pcnt, act_name)

            counts = pd.read_parquet(
                f"./data/output_data/norm_df/train/{norm}_{dbl}_{pcnt}_train.parquet"
            )
            counts.rename(counts["gene_name"], inplace=True)
            counts = counts.drop(columns=["gene_name"])
            counts_train = counts.T

            counts_test = pd.read_parquet(
                f"./data/output_data/norm_df/test/{norm}_{dbl}_{pcnt}_test.parquet"
            )
            counts_test.rename(counts_test["gene_name"], inplace=True)
            counts_test = counts_test.drop(columns=["gene_name"])
            counts_test = counts_test.T

            counts_ten_train = torch.from_numpy(
                counts_train.to_numpy(copy=True)
            ).float()
            counts_ten_test = torch.from_numpy(
                counts_test.to_numpy(copy=True)
            ).float()

            train_loader = DataLoader(
                TensorDataset(counts_ten_train), batch_size=BATCH_SIZE, shuffle=True
            )
            test_loader = DataLoader(
                TensorDataset(counts_ten_test), batch_size=BATCH_SIZE, shuffle=False
            )

            model = VAE(
                input_dim=counts_ten_train.shape[1], act_fun=act_fun
            ).to(device)
            optimizer = optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-3)

            best_val_loss = float("inf")
            best_state = None
            epochs_without_improvement = 0

            for epoch in range(MAX_EPOCHS):
                beta = min(1.0, (epoch + 1) / KL_WARMUP_EPOCHS)
                train_loss, train_recon, train_kl = run_epoch(
                    train_loader, model, optimizer, beta=beta
                )
                val_loss, val_recon, val_kl = run_epoch(
                    test_loader, model, beta=beta
                )

                print(
                    f"Epoch {epoch + 1:03d} | beta={beta:.2f} "
                    f"| train={train_loss:.2f} (recon={train_recon:.2f}, kl={train_kl:.2f}) "
                    f"| val={val_loss:.2f} (recon={val_recon:.2f}, kl={val_kl:.2f})"
                )

                if beta < 1.0:
                    continue

                if math.isfinite(val_loss) and val_loss < best_val_loss:
                    best_val_loss = val_loss
                    best_state = copy.deepcopy(model.state_dict())
                    epochs_without_improvement = 0
                else:
                    epochs_without_improvement += 1
                    if epochs_without_improvement >= PATIENCE:
                        print(f"Early stopping after epoch {epoch + 1}.")
                        break
              
            if best_state is None:
                with torch.no_grad():
                    _, mu_test_check, _ = model(
                        counts_ten_test.to(device), sample=False
                    )
                if torch.isfinite(mu_test_check).all():
                    print(
                        f"[WARNING] Using final model state for norm={norm}, pcnt={pcnt}, act={act_name} "
                        f"(no improvement after warmup)."
                    )
                    best_state = copy.deepcopy(model.state_dict())
                else:
                    print(
                        f"[WARNING] Skipping norm={norm}, pcnt={pcnt}, act={act_name}: "
                        f"latent outputs are non-finite."
                    )
                    continue

            model.load_state_dict(best_state)
            model.eval()

            with torch.no_grad():
                _, mu_train, _ = model(counts_ten_train.to(device), sample=False)
                _, mu_test, _ = model(counts_ten_test.to(device), sample=False)
                Z_train = mu_train.cpu().numpy()
                Z_test = mu_test.cpu().numpy()

            print("Training latent space:", Z_train.shape)

            latent_cols = [f"latent_{i + 1}" for i in range(Z_train.shape[1])]
            Z_train_df = pd.DataFrame(
                Z_train, index=counts_train.index, columns=latent_cols
            )
            Z_test_df = pd.DataFrame(
                Z_test, index=counts_test.index, columns=latent_cols
            )

            conc_df = pd.concat([Z_train_df, Z_test_df], ignore_index=False)
            conc_df = conc_df.rename_axis("sampleID").reset_index()
            conc_df.to_parquet(
                f"./results/ae_matrix/conc_{norm}_{pcnt}_{act_name}_lat_BVAE.parquet"
            )