import React, { useState, useEffect, useCallback } from 'react';
import { makeStyles } from '@material-ui/core/styles';
import Grid from '@material-ui/core/Grid';
import IconButton from '@material-ui/core/IconButton';
import TextField from '@material-ui/core/TextField';
import Menu from '@material-ui/core/Menu';
import MenuItem from '@material-ui/core/MenuItem';
import Tooltip from '@material-ui/core/Tooltip';

import ListIcon from '@material-ui/icons/List';
import AddBoxIcon from '@material-ui/icons/AddBox';
import PlaylistAddIcon from '@material-ui/icons/PlaylistAdd';

import { json_get } from 'etna-js/utils/fetch';
import { magmaPath } from 'etna-js/api/magma_api';

import { MagmaRules } from '../utils/rules';

const useStyles = makeStyles((theme) => ({
  main: {
    width: 'auto'
  }
}));

const GnomonToolbar = ({ project_name }:{ project_name: string }) => {
  const classes = useStyles();

  const [rules, setRules] = useState<string[] | null>(null);
  const [anchorEl, setAnchorEl] = React.useState<HTMLElement | null>(null);

  const onSelectRule = useCallback(rule => {
    setAnchorEl(null);
    window.location.href = `/${project_name}/create/${rule}`;
  }, []);

  const onClickBulkCreate = () => { 
    window.location.href = `/${project_name}/create`;
  };

  const onClickBrowse = () => {
    window.location.href = `/${project_name}/browse`;
  };

  useEffect(() => {
    async function fetchRules() {
      try {
        const { config }: { config: MagmaRules } = await json_get(magmaPath(`gnomon/${project_name}`));
        setRules(Object.keys(config.rules));
      } catch (error) {
        setRules([]);
        console.error(`Error fetching rules: ${error}`);
      }
    }

    fetchRules();
  }, []);

  return (
    <Grid item className={classes.main} alignItems='center' container>
          <Tooltip title="Browse identifiers">
            <IconButton
              color="secondary"
              size="small"
              onClick={onClickBrowse}
            >
              <ListIcon fontSize="small"/>
            </IconButton>
          </Tooltip>
          <Tooltip title="Create an identifier">
            <IconButton
              size="small"
              disableRipple
              onClick={ (e) => setAnchorEl(e.currentTarget) }>
              <AddBoxIcon fontSize="small"/>
            </IconButton>
          </Tooltip>
          <Menu
            anchorEl={anchorEl}
            keepMounted
            open={Boolean(anchorEl)}
            onClose={() => setAnchorEl(null)}>
            {
              rules && rules.map(
                rule => <MenuItem
                  key={rule}
                  onClick={() => onSelectRule(rule)}
                  value={rule}>{rule}</MenuItem>
              )
            }
          </Menu>
          <Tooltip title="Create many identifiers">
            <IconButton
              color="secondary"
              size="small"
              onClick={onClickBulkCreate}
              disabled={!(rules && rules.length)}
            >
              <PlaylistAddIcon fontSize="small"/>
            </IconButton>
          </Tooltip>

     </Grid>
  );
};

export default GnomonToolbar;
