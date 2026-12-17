# Caddy with the rate-limit plugin, which the standard image does not include.
# Built by compose.yaml; nothing here needs to be run by hand.

ARG CADDY_VERSION=2.11

FROM caddy:${CADDY_VERSION}-builder AS build
RUN xcaddy build --with github.com/mholt/caddy-ratelimit

FROM caddy:${CADDY_VERSION}
COPY --from=build /usr/bin/caddy /usr/bin/caddy
