# DeepVir 2.0 — Shiny for Python Web Dashboard

O **DeepVir Web Dashboard** (`pipeline/web/app.py`) substitui a antiga interface desktop Tkinter por uma aplicação web leve em **Shiny for Python**, projetada especificamente para rodar em **Virtual Machines (VMs)**, **Windows + WSL2**, **Linux**, **macOS** e clusters **HPC (Slurm)** sem overhead gráfico (X11/WSLg).

---

## Principais Vantagens

1. **Zero overhead gráfico (X11/WSLg):** Roda como um servidor HTTP leve (`uvicorn` + `shiny`) dentro do próprio ambiente Conda `DeepVir` e gera um link para abrir no navegador.
2. **Jobs 100% desacoplados (`start_new_session`):** Ao clicar em **[RUN] Launch Detached Pipeline**, o `DeepVir.py` é iniciado em uma sessão independente do sistema operacional, gravando status e saída diretamente em `logs/runs/<run_id>/`.
   - Você pode **fechar a aba do navegador** ou clicar em **`Shutdown UI (Keep Jobs)`** (ou `Ctrl+C` no terminal) para liberar 100% da RAM da interface para etapas pesadas (como a redução do banco RVDB de ~40 GB).
   - O Snakemake continua executando normalmente. Basta abrir a interface novamente depois para acompanhar o progresso, ver o log ou inspecionar resultados.
3. **Leitura de logs com memória limitada (`tail`):** Apenas as últimas 350 linhas do log são carregadas na interface, evitando vazamentos de memória em execuções longas.
4. **Relatórios HTML nativos:** MultiQC, Krona, Diversity Report e Snakemake Report abrem diretamente via `<iframe>` ou nova aba do navegador.

---

## Como Iniciar

### Instalação Única (se atualizar um ambiente Conda existente)
```bash
conda activate DeepVir
conda install -y -c conda-forge shiny uvicorn
# ou: pip install shiny uvicorn
```

### Inicialização Rápida
- **Linux / WSL / VM / HPC:**
  ```bash
  ./DeepVir_gui.sh
  # ou diretamente:
  python3 DeepVir.py --web
  ```
- **Windows (WSL2):** Duplo-clique em **`DeepVir_gui.bat`** (sobe o servidor no WSL sem WSLg e abre o link no navegador do Windows).
- **macOS:** Duplo-clique em **`DeepVir_gui.command`**.

### Uso em Servidor Slurm (HPC) com Túnel SSH

#### 1. Subir a interface no nó de login do cluster
Conecte no servidor Slurm por SSH e inicie o dashboard web sem tentar abrir navegador local:
```bash
conda activate DeepVir
cd /caminho/para/DeepVir
python3 DeepVir.py --web --host 127.0.0.1 --port 8765 --no-browser
```

#### 2. Abrir o túnel SSH a partir do seu computador pessoal
Em um **segundo terminal no seu computador local** (Windows PowerShell, macOS ou Linux):
```bash
ssh -N -L 8765:127.0.0.1:8765 <seu_usuario>@<servidor_slurm>
```
Depois abra **`http://127.0.0.1:8765`** no seu navegador local.

#### 3. Configurar o pipeline para Slurm na interface
1. No cabeçalho superior, marque **`[HPC] Cluster (Slurm)`** (seleciona automaticamente `--profile profile_slurm` e `--jobs 15`).
2. Em **Temporary Scratch Directory (`--temp-dir`)**, informe o **scratch compartilhado** entre os nós de computação (ex.: `/scratch/$USER` ou `/scr/$USER`) — **nunca `/tmp`**.
3. Na aba **2. Profile & Rule Resources**, ajuste `runtime`, `mem_mb`, `threads` e salve em `pipeline/profiles/profile_slurm/config.yaml`. (Se seu cluster exigir partição/conta específica do Slurm, adicione `slurm_partition: <nome>` ou `slurm_account: <conta>` dentro de `default-resources:` nesse arquivo).
4. Clique em **`[RUN] Launch Detached Pipeline`**. O Snakemake passará a submeter cada regra como um job Slurm (`squeue -u $USER`).
5. Você pode clicar em **`Shutdown UI (Keep Jobs)`** e encerrar o túnel SSH.

> **Importante para clusters que encerram processos no nó de login após logout:**
> Se o seu cluster Slurm mata processos em background no nó de login quando você desconecta do SSH, configure tudo na Aba 1, copie o comando exibido em **"Generated CLI Command Preview"** e submeta o orquestrador Snakemake como um job leve via `sbatch`:
> ```bash
> sbatch --job-name=deepvir_master --cpus-per-task=1 --mem=4G --time=48:00:00 \
>   --output=logs/deepvir_master_%j.log \
>   --wrap="conda activate DeepVir && python3 DeepVir.py --input ... --output ... --temp-dir /scratch/$USER --profile profile_slurm --jobs 15 ..."
> ```
> Esse job master leve consome apenas 1 CPU / ~4 GB e coordena todas as regras pesadas na fila Slurm sem depender do nó de login.

### Disparo Direto em Background via CLI (`--detach`)
Também é possível disparar jobs desacoplados pela linha de comando e monitorá-los depois na aba **3. Detached Jobs & Live Console**:
```bash
python3 DeepVir.py --detach --input data --output results --temp-dir ./tmp_scratch --assembly --assembler megahit --diamond
```

---

## Dica para Redução do Banco RVDB (~40 GB) em VMs

- **Evite `/tmp` como `--temp-dir` em VMs/WSL2:** Use um diretório em disco com espaço livre (ex.: `tmp_scratch/` no diretório do projeto). A interface exibe um alerta automático caso `/tmp` seja selecionado.
- **Limite a RAM na Aba 2 (`Profile & Rule Resources`):** Ajuste `linclust_rvdb_prot_fasta`, `dedup_rvdb_prot_fasta` e `makedb_rvdb_prot_diamond` de acordo com a memória disponível da VM e clique em **`Shutdown UI (Keep Jobs)`** após disparar a execução.
