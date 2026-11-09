{
  inputs = {
    nixpkgs.url = "github:/nixos/nixpkgs?ref=nixos-unstable";
  };

  outputs = { nixpkgs, ... }:
    let
      system = "x86_64-linux";
      pkgs = import nixpkgs {
        inherit system;
      };

      PGDATA = "${toString ./.}/.pg";
      PORT = "5432";
      CRSRA = "SRR14243987";
      postgresConf = pkgs.writeText "postgresql.conf"
          ''
            # Add Custom Settings
            log_min_messages = warning
            log_min_error_statement = error
            log_min_duration_statement = 100  # ms
            log_connections = on
            log_disconnections = on
            log_duration = on
            #log_line_prefix = '[] '
            log_timezone = 'UTC'
            log_statement = 'all'
            log_directory = 'pg_log'
            log_filename = 'postgresql-%Y-%m-%d_%H%M%S.log'
            logging_collector = on
            log_min_error_statement = error
            listen_addresses = '''
            unix_socket_directories = '${PGDATA}'
          '';

      enter-env-pg-command = pkgs.writeShellScriptBin "enter-env-pg" ''
        psql -p $PGPORT -U postgres
      '';

      fsh = pkgs.buildFHSEnv rec {
        name = "immune-nets";

        targetPkgs = _: [
          pkgs.micromamba
          pkgs.postgresql_15
          pkgs.alembic
          enter-env-pg-command
          pkgs.jupyter
        ];

        profile = ''
          set -e

          export MAMBA_ROOT_PREFIX=''${HOME}/.mamba

          # Check if the environment already exists
          if ! micromamba env list | grep -q "$MAMBA_ROOT_PREFIX/envs/${name}"; then
            echo "Creating environment '${name}'..."
            micromamba create -q -y -n ${name}
          else
            echo "Environment '${name}' already exists. Skipping creation."
          fi

          echo "$MAMBA_ROOT_PREFIX/envs/${name}"
          chmod u+w "$MAMBA_ROOT_PREFIX/envs/${name}"

          # Install packages only if env.yml has been updated
          if [ ! -f "$MAMBA_ROOT_PREFIX/envs/${name}/.env-hash" ] ||
             ! sha256sum -c "$MAMBA_ROOT_PREFIX/envs/${name}/.env-hash"
          then
              echo "Installing/updating packages from environment files..."
              micromamba install -y -n ${name} -f env.yml
              sha256sum env.yml dev-env.yml > "$MAMBA_ROOT_PREFIX/envs/${name}/.env-hash"
          else
            echo "Packages already installed. Skipping."
          fi

          # Setup: other env variables
          export SRA=${CRSRA}
          export PGPORT="${PORT}"
          export PGHOST="${PGDATA}"
          export PGDATA="${PGDATA}"
          if [ ! -d ${PGDATA} ]; then
            pg_ctl initdb -D ${PGDATA} -o "-U postgres --no-locale"
            cat "${postgresConf}" >> ${PGDATA}/postgresql.conf
          fi

          pg_ctl -D ${PGDATA} start

          # Wait for DB to come online
          until pg_isready -p $PGPORT -h "$PGHOST" -U postgres >/dev/null 2>&1; do
            echo "Waiting for PostgreSQL to start..."
            sleep 1
          done

          # Create immune_nets DB if missing
          if ! psql -U postgres -tAc "SELECT 1 FROM pg_database WHERE datname='immune_nets'" | grep -q 1; then
            echo "Creating database 'immune_nets'..."
            createdb -U postgres immune_nets
          else
            echo "Database 'immune_nets' already exists."
          fi

          echo "Database ready."

          echo initiating subshell
          echo all done - exit subshell to shutdown postgress

          if [ -n "$NIX_SHELL_COMMAND" ]; then
            $NIX_SHELL_COMMAND
          else
            bash
          fi

          pg_ctl stop 
          echo postgresql shutdown correctly - you may exit the shell now

          set +e
        '';

        # Activate the environment directly.
        # The nixpkgs micromamba binary is named ".mamba-wrapped",
        # which breaks `micromamba shell hook` name detection, so we
        # skip the hook and eval the activation script instead.
        #
        # Also allows for both:
        # * micromamba environment visibility
        # * ensuring that env is activated only once
        runScript = ''
          bash --rcfile <(
            echo 'eval "$(micromamba shell activate --shell posix --name ${name})"'
          )
        '';
      };
    in
    {
      devShells.${system}.default = fsh.env;

    };
}
