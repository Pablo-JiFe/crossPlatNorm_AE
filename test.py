import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import TensorDataset, DataLoader
from torch_snippets import *
import random

random.seed(37)

device = "cuda" if torch.cuda.is_available() else "cpu"
qn = ["qn", "npn", "tdmn", "z", "no"]
ac_fun = [nn.GELU(), nn.ReLU(), nn.Tanh()]
prcnt = list(range(0, 101, 10))

for norm in qn:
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


            class AutoEncoder(nn.Module):
                def __init__(self, input_dim, latent_dim = 15):
                    super().__init__()

                    hidden_1 = input_dim // 6
                    hidden_2 = hidden_1 // 4
                    hidden_3 = hidden_2 // 2
                    hidden_4 = hidden_3 // 2

                    
                    # Encoder
                    self.encoder = nn.Sequential(
                    nn.Linear(input_dim, hidden_1) ,
                    nn.LayerNorm(hidden_1),
                    nn.GELU(),
                    nn.Linear(hidden_1, hidden_2),
                    nn.LayerNorm(hidden_2),
                    nn.GELU(),
                    nn.Linear(hidden_2, hidden_3),
                    nn.LayerNorm(hidden_3),
                    nn.GELU(),
                    nn.Linear(hidden_3, hidden_4),
                    nn.LayerNorm(hidden_4),
                    nn.GELU(),
                    nn.Linear(hidden_4, latent_dim)
                    )
                    self.decoder = nn.Sequential(
                    nn.Linear(latent_dim, hidden_4),
                    nn.LayerNorm(hidden_4),
                    nn.GELU(),
                    nn.Linear(hidden_4, hidden_3),
                    nn.LayerNorm(hidden_3),
                    nn.GELU(),
                    nn.Linear(hidden_3, hidden_2),
                    nn.LayerNorm(hidden_2),
                    nn.GELU(),
                    nn.Linear(hidden_2, hidden_1),
                    nn.LayerNorm(hidden_1),
                    nn.GELU(),
                    nn.Linear(hidden_1, input_dim)
                    )
                    
                def forward(self, x):
                    to_latent = self.encoder(x)
                    decode = self.decoder(to_latent)
                    return decode

            model = AutoEncoder(input_dim=counts_ten_train.shape[1]).to(device)
            optimizer = optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
            criterion = nn.HuberLoss()
            epochs = 3


            def train_batch(batch, model, criterion, optimizer):
                model.train()
                optimizer.zero_grad()
                input = batch[0].to(device)
                output = model(input)
                loss = criterion(output, input)
                loss.backward()
                optimizer.step()
                return loss.item()


            @torch.no_grad()
            def validate_batch(batch, model, criterion):
                model.eval()
                input = batch[0].to(device)
                output = model(input)
                loss = criterion(output, input)
                return loss.item()


            log = Report(epochs)

            for epoch in range(epochs):

                N = len(train_loader)
                train_loss = 0
                for batch in train_loader:
                    loss = train_batch(batch, model, criterion, optimizer)
                    train_loss += loss
                train_loss /= N

                val_loss = 0
                for batch in test_loader:
                    val_loss += validate_batch(batch, model, criterion)
                val_loss /= len(test_loader)

                log.record(pos=epoch + 1, trn_loss=train_loss, val_loss=val_loss, end='\r')
                log.report_avgs(epoch + 1)


            model.eval()

            with torch.no_grad():
                X_train = counts_ten_train.to(device)
                X_test = counts_ten_test.to(device)

                Z_train = model.encoder(X_train).cpu().numpy()
                Z_test = model.encoder(X_test).cpu().numpy()

            print("Training latent space:", Z_train.shape)
            print("Test latent space:", Z_test.shape)



            latent_cols = [f"latent_{i+1}" for i in range(Z_train.shape[1])]

            Z_train_df = pd.DataFrame(
                Z_train,
                index=counts_train.index,
                columns=latent_cols
            )

            Z_test_df = pd.DataFrame(
                Z_test,
                index=counts_test.index,
                columns=latent_cols
            )

            conc_df = pd.concat([Z_train_df, Z_test_df], ignore_index = False)

            conc_df = conc_df.rename_axis("sampleID").reset_index()

            conc_df.to_parquet(f"./results/ae_matrix/conc_{norm}_{pcnt}_{str(act_fun)[0:4]}_lat.parquet")






